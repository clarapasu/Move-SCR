// =============================================================================
// Move-SCR likelihood (RWMove-SCR and OUMove-SCR) with disc detection
// Clara Panchaud
//
// The movement of an individual is a continuous-time Markov chain on a grid of
// S cells (generator Q). While in cell s it is detected by camera k at rate
// lambda0 * w_sk, where w_sk is the fraction of cell s covered by the detection
// disc of camera k. The detection history of an individual is therefore a
// marked Markov-modulated Poisson process (MMMPP), whose likelihood is computed
// with the forward algorithm:
//
//   f(w | s) = pi(s) R(t_1) Lambda_k1 R(t_2 - t_1) Lambda_k2 ... R(T - t_J) 1,
//   R(t)     = exp{(Q - Lambda) t},
//
// where Lambda_k = diag(lambda0 * w_.k) and Lambda = sum_k Lambda_k.
// Vector-matrix products v R(t) are computed by uniformisation, which only
// needs sparse products with Q (cost O(S nu t), with nu the uniformisation
// rate). The likelihood is integrated over activity centres s by quadrature on
// a mesh of points, and conditioned on detection (see Equations (1)-(5) of the
// paper).
//
// The code is written so that one function evaluation is parallelised with
// OpenMP over (activity-centre point, individual) pairs.
// =============================================================================

#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <cstddef>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <Rcpp.h>

namespace movescr {

// -----------------------------------------------------------------------------
// Problem data. Arrays are owned by R; the struct only holds pointers.
// -----------------------------------------------------------------------------
struct Problem {
  int S = 0;     // number of grid cells (states)
  int nac = 0;   // number of activity-centre points used for integration
  int nobs = 0;  // number of detected individuals
  int J = 0;     // number of cameras

  const double *sx = nullptr, *sy = nullptr;  // x, y coordinates of the cell centres
  const double *ax = nullptr, *ay = nullptr;  // x, y coordinates of the activity-centre points

  // Neighbour structure of the grid in compressed sparse row (CSR) form, 0-based:
  // the neighbours of cell j are ci[rp[j]], ..., ci[rp[j + 1] - 1].
  const int *rp = nullptr, *ci = nullptr;

  // Detection weights in CSR form by camera, 0-based: camera k covers cells
  // wc[wp[k]], ..., wc[wp[k + 1] - 1] with weights wv[...] (fraction of the cell
  // inside the disc).
  const int *wp = nullptr, *wc = nullptr;
  const double *wv = nullptr;

  std::vector<double> wsum;  // sum over cameras of the weights of each cell (length S)

  double d = 0.5;            // grid spacing
  double T = 0.0;            // end of the survey
  double t0 = 0.0;           // start of the survey
  int init_mode = 1;         // initial distribution: 0 = uniform, 1 = stationary

  const int *n_det = nullptr;  // number of detections of each individual (length nobs)
  const double *tt = nullptr;  // detection times, by individual and in time order
  const int *kk = nullptr;     // camera of each detection (0-based)
};

// Quantities that depend on the activity centre: initial distribution and
// uniformised transition matrix P = I + (Q - Lambda) / nu.
struct ACData {
  std::vector<double> pv;  // off-diagonal entries of P, in CSR order
  std::vector<double> pd;  // diagonal of P
  std::vector<double> pi;  // initial distribution
  double nu = 1.0;         // uniformisation rate
};

// Work vectors, one set per thread
struct Work {
  std::vector<double> a, b, r, v, z;
  explicit Work(int S) : a(S), b(S), r(S), v(S), z(S) {}
};

// -----------------------------------------------------------------------------
// Stationary distribution by detailed balance.
// The movement chain is reversible: moves along x depend only on x and moves
// along y only on y, so that pi(x, y) = pi_x(x) pi_y(y) on the full lattice,
// and restricting a reversible chain to a region keeps it reversible. Hence
// log pi_k = log pi_j + log q_jk - log q_kj along any path of neighbouring
// cells. Cost O(S); no linear system is solved.
// -----------------------------------------------------------------------------
static void stationary_db(const Problem& P, const std::vector<double>& qv, std::vector<double>& pi) {
  const int S = P.S;
  std::vector<double> lp(S, 0.0);
  std::vector<char> seen(S, 0);
  std::vector<int> queue;
  queue.reserve(S);
  seen[0] = 1;
  queue.push_back(0);
  for (size_t head = 0; head < queue.size(); ++head) {  // breadth-first search
    const int j = queue[head];
    for (int e = P.rp[j]; e < P.rp[j + 1]; ++e) {
      const int k = P.ci[e];
      if (k == j || seen[k]) continue;
      double qkj = -1.0;
      for (int f = P.rp[k]; f < P.rp[k + 1]; ++f)
        if (P.ci[f] == j) { qkj = qv[f]; break; }
      if (!(qkj > 0.0) || !(qv[e] > 0.0)) throw std::runtime_error("neighbour structure is not symmetric");
      lp[k] = lp[j] + std::log(qv[e]) - std::log(qkj);
      seen[k] = 1;
      queue.push_back(k);
    }
  }
  if ((int)queue.size() != S) throw std::runtime_error("the grid is not connected");
  const double m = *std::max_element(lp.begin(), lp.end());
  pi.resize(S);
  double sum = 0.0;
  for (int i = 0; i < S; ++i) { pi[i] = std::exp(lp[i] - m); sum += pi[i]; }
  for (int i = 0; i < S; ++i) pi[i] /= sum;
}

// -----------------------------------------------------------------------------
// Transition rates for activity centre a (discretised OU process; alpha = 0
// gives the random walk):
//   q_rs = sigma^2 / (2 d^2) - alpha (x_r - mu) . (x_s - x_r) / (2 d^2),
// set to 1e-10 if negative. Then the initial distribution and the uniformised
// matrix P = I + (Q - Lambda) / nu.
// -----------------------------------------------------------------------------
static void build_ac(const Problem& P, int a, double sigma2, double alpha, double lambda0,
                     ACData& out, std::vector<double>& qv, std::vector<double>& qd) {
  const int S = P.S, nnz = P.rp[S];
  qv.assign(nnz, 0.0);
  qd.assign(S, 0.0);
  const double d = P.d;
  const double base = sigma2 / (2.0 * d * d);
  const double ddiv = 2.0 * d * d;
  const double mux = P.ax[a], muy = P.ay[a];
  for (int j = 0; j < S; ++j) {
    const double dispx = P.sx[j] - mux, dispy = P.sy[j] - muy;
    double sumr = 0.0;
    for (int e = P.rp[j]; e < P.rp[j + 1]; ++e) {
      const int k = P.ci[e];
      if (k == j) { qv[e] = 0.0; continue; }
      const double drift_dot = dispx * (P.sx[k] - P.sx[j]) + dispy * (P.sy[k] - P.sy[j]);
      double r = base - alpha * drift_dot / ddiv;
      if (r < 0.0) r = 1e-10;
      qv[e] = r;
      sumr += r;
    }
    qd[j] = -sumr;
  }
  if (P.init_mode == 0) {
    out.pi.assign(S, 1.0 / S);
  } else {
    stationary_db(P, qv, out.pi);
  }

  double nu = 0.0;
  for (int j = 0; j < S; ++j) nu = std::max(nu, -qd[j] + lambda0 * P.wsum[j]);
  if (!(nu > 0.0)) nu = 1.0;
  nu *= (1.0 + 1e-9);
  out.nu = nu;
  out.pv.resize(nnz);
  out.pd.resize(S);
  for (int e = 0; e < nnz; ++e) out.pv[e] = qv[e] / nu;
  for (int j = 0; j < S; ++j) out.pd[j] = 1.0 - (-qd[j] + lambda0 * P.wsum[j]) / nu;
}

// -----------------------------------------------------------------------------
// v <- v exp{(Q - Lambda) tau} by uniformisation:
//   v exp{(Q - Lambda) tau} = sum_k Poisson(k; nu tau) v P^k.
// Long intervals are split into steps with nu tau <= 256 for numerical
// stability; the series is truncated once the Poisson weights are negligible.
// -----------------------------------------------------------------------------
static void propagate(const Problem& P, const ACData& d, double* v, double tau, Work& w) {
  if (!(tau > 0.0)) return;
  const int S = P.S;
  const double XMAX = 256.0;
  const double xt = d.nu * tau;
  int m = (int)std::ceil(xt / XMAX);
  if (m < 1) m = 1;
  const double x = xt / m;
  const int kmax = (int)(x + 40.0 * std::sqrt(x) + 60.0);
  const double *pv = d.pv.data(), *pd = d.pd.data();
  for (int step = 0; step < m; ++step) {
    double *cur = w.a.data(), *nxt = w.b.data(), *res = w.r.data();
    const double w0 = std::exp(-x);
    for (int i = 0; i < S; ++i) { cur[i] = v[i]; res[i] = w0 * v[i]; }
    double wk = w0;
    for (int k = 1; k <= kmax; ++k) {
      for (int i = 0; i < S; ++i) nxt[i] = cur[i] * pd[i];
      for (int j = 0; j < S; ++j) {
        const double cj = cur[j];
        if (cj == 0.0) continue;
        for (int e = P.rp[j]; e < P.rp[j + 1]; ++e) nxt[P.ci[e]] += cj * pv[e];
      }
      std::swap(cur, nxt);
      wk *= x / k;
      for (int i = 0; i < S; ++i) res[i] += wk * cur[i];
      if (k > x && wk < 1e-18) break;
    }
    for (int i = 0; i < S; ++i) v[i] = res[i];
  }
}

// -----------------------------------------------------------------------------
// log f(w_i | s_a): scaled forward algorithm for individual i and activity
// centre a. `off` is the position of the individual's first detection in tt/kk.
// -----------------------------------------------------------------------------
static double ind_loglik(const Problem& P, const ACData& d, double lambda0, int i, long off, Work& w) {
  const int S = P.S, U = P.n_det[i];
  const double* t = P.tt + off;
  const int* kk = P.kk + off;
  double* v = w.v.data();
  double* z = w.z.data();
  const double NEG = -std::numeric_limits<double>::infinity();

  for (int k = 0; k < S; ++k) v[k] = d.pi[k];
  double tprev = P.t0, lp = 0.0;
  for (int u = 0; u < U; ++u) {
    propagate(P, d, v, t[u] - tprev, w);  // no detection between detections
    tprev = t[u];
    // detection by camera k: v <- v Lambda_k, with Lambda_k = diag(lambda0 w_.k)
    std::fill(z, z + S, 0.0);
    double c = 0.0;
    const int k = kk[u];
    for (int e = P.wp[k]; e < P.wp[k + 1]; ++e) {
      const int s = P.wc[e];
      const double val = v[s] * lambda0 * P.wv[e];
      z[s] = val;
      c += val;
    }
    if (!(c > 0.0)) return NEG;
    lp += std::log(c);  // rescale to avoid underflow
    for (int s = 0; s < S; ++s) v[s] = z[s] / c;
  }
  propagate(P, d, v, P.T - tprev, w);  // no detection until the end of the survey
  double sum = 0.0;
  for (int k = 0; k < S; ++k) sum += v[k];
  if (!(sum > 0.0)) return NEG;
  return lp + std::log(sum);
}

// p(theta | s_a) = 1 - pi R(T) 1: probability of at least one detection
static double ac_pdet(const Problem& P, const ACData& d, Work& w) {
  double* v = w.v.data();
  for (int k = 0; k < P.S; ++k) v[k] = d.pi[k];
  propagate(P, d, v, P.T - P.t0, w);
  double sum = 0.0;
  for (int k = 0; k < P.S; ++k) sum += v[k];
  return 1.0 - sum;
}

static int resolve_threads(int n) {
#ifdef _OPENMP
  if (n <= 0) n = omp_get_max_threads();
  return std::max(1, n);
#else
  (void)n;
  return 1;
#endif
}

// -----------------------------------------------------------------------------
// All (activity centre, individual) terms. For each activity-centre point a,
// lp_out[a * (nobs + 1) + i] is log f(w_i | s_a) for i < nobs, and the last
// entry is p(theta | s_a).
// theta = (log sigma^2, log alpha, log lambda0); alpha = 0 when theta[1] = -Inf.
// -----------------------------------------------------------------------------
static void run_tasks(const Problem& P, const double* theta, int nthreads, std::vector<double>& lp_out) {
  const double sigma2 = std::exp(theta[0]), alpha = std::exp(theta[1]), lambda0 = std::exp(theta[2]);
  const int nac = P.nac, nobs = P.nobs, per = nobs + 1;
  std::vector<long> offs(nobs + 1, 0);
  for (int i = 0; i < nobs; ++i) offs[i + 1] = offs[i] + P.n_det[i];

  std::vector<ACData> acs(nac);
  lp_out.assign((size_t)nac * per, 0.0);
  const long ntask = (long)nac * per;
  bool failed = false;
#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> qv, qd;
#pragma omp for schedule(dynamic, 1)
    for (int a = 0; a < nac; ++a) {
      try {
        build_ac(P, a, sigma2, alpha, lambda0, acs[a], qv, qd);
      } catch (...) {
#pragma omp critical
        failed = true;
      }
    }
    Work* w = nullptr;
    try {
      w = new Work(P.S);
    } catch (...) {
#pragma omp critical
      failed = true;
    }
#pragma omp for schedule(dynamic, 1)
    for (long task = 0; task < ntask; ++task) {
      if (failed || !w) continue;
      try {
        const int a = (int)(task / per), i = (int)(task % per);
        lp_out[task] = (i < nobs) ? ind_loglik(P, acs[a], lambda0, i, offs[i], *w) : ac_pdet(P, acs[a], *w);
      } catch (...) {
#pragma omp critical
        failed = true;
      }
    }
    delete w;
  }
  if (failed) throw std::runtime_error("likelihood evaluation failed (is the grid connected?)");
}

// -----------------------------------------------------------------------------
// Negative log-likelihood conditional on detection (Equation (1) of the paper),
// with uniform weights 1 / nac over the activity-centre points:
//   -sum_i log{ mean_a f(w_i | s_a) } + n log{ mean_a p(theta | s_a) }
// -----------------------------------------------------------------------------
static double nll(const Problem& P, const double* theta, int nthreads_in) {
  std::vector<double> lp;
  run_tasks(P, theta, resolve_threads(nthreads_in), lp);
  const int nac = P.nac, nobs = P.nobs, per = nobs + 1;
  double out = 0.0;
  for (int i = 0; i < nobs; ++i) {  // log-sum-exp over activity centres
    double m = -std::numeric_limits<double>::infinity();
    for (int a = 0; a < nac; ++a) m = std::max(m, lp[(size_t)a * per + i]);
    if (!std::isfinite(m)) return std::numeric_limits<double>::infinity();
    double s = 0.0;
    for (int a = 0; a < nac; ++a) s += std::exp(lp[(size_t)a * per + i] - m);
    out -= m + std::log(s / nac);
  }
  double pdet = 0.0;
  for (int a = 0; a < nac; ++a) pdet += lp[(size_t)a * per + nobs];
  if (pdet <= 1e-12) pdet = 1e-12;
  out += nobs * std::log(pdet / nac);
  return out;
}

static std::vector<double> pdet_per_ac(Problem P, const double* theta, int nthreads_in) {
  P.nobs = 0;
  std::vector<double> lp;
  run_tasks(P, theta, resolve_threads(nthreads_in), lp);
  return lp;
}

static void set_wsum(Problem& P) {
  P.wsum.assign(P.S, 0.0);
  for (int j = 0; j < P.J; ++j)
    for (int e = P.wp[j]; e < P.wp[j + 1]; ++e) P.wsum[P.wc[e]] += P.wv[e];
}

}  // namespace movescr

// =============================================================================
// R interface (internal functions; see R/likelihood.R for the R wrappers)
// =============================================================================
using namespace Rcpp;

static movescr::Problem make_problem(const NumericMatrix& cell_xy, const NumericMatrix& ac_xy,
                                     const IntegerVector& row_ptr, const IntegerVector& col_idx,
                                     const IntegerVector& w_ptr, const IntegerVector& w_cell,
                                     const NumericVector& w_val, double spacing,
                                     double T, double t0, int init) {
  const int S = cell_xy.nrow();
  if (cell_xy.ncol() != 2 || ac_xy.ncol() != 2) stop("coordinate matrices need 2 columns");
  if (row_ptr.size() != S + 1 || row_ptr[S] != col_idx.size()) stop("bad neighbour structure");
  if (w_ptr.size() < 2 || w_ptr[w_ptr.size() - 1] != w_cell.size() || w_cell.size() != w_val.size())
    stop("bad detection weights (w_ptr / w_cell / w_val)");
  for (int e = 0; e < w_cell.size(); ++e)
    if (w_cell[e] < 0 || w_cell[e] >= S) stop("w_cell out of range (must be 0-based)");
  if (init < 0 || init > 1) stop("init must be 0 (uniform) or 1 (stationary)");
  movescr::Problem P;
  P.S = S;
  P.nac = ac_xy.nrow();
  P.J = w_ptr.size() - 1;
  P.sx = &cell_xy[0];
  P.sy = &cell_xy[0] + S;
  P.ax = &ac_xy[0];
  P.ay = &ac_xy[0] + P.nac;
  P.rp = &row_ptr[0];
  P.ci = col_idx.size() ? &col_idx[0] : nullptr;
  P.wp = &w_ptr[0];
  P.wc = w_cell.size() ? &w_cell[0] : nullptr;
  P.wv = w_val.size() ? &w_val[0] : nullptr;
  P.d = spacing;
  P.T = T;
  P.t0 = t0;
  P.init_mode = init;
  movescr::set_wsum(P);
  return P;
}

// Negative log-likelihood of Move-SCR.
// theta = c(log sigma^2, log alpha, log lambda0); use log alpha = -Inf for RWMove-SCR.
// n_det: detections per individual; tt: detection times; kk: camera of each
// detection (0-based); init: 0 = uniform, 1 = stationary initial distribution.
// [[Rcpp::export(.movescr_nll_cpp)]]
double movescr_nll_cpp(NumericVector theta, NumericMatrix cell_xy, NumericMatrix ac_xy,
                       IntegerVector row_ptr, IntegerVector col_idx,
                       IntegerVector w_ptr, IntegerVector w_cell, NumericVector w_val,
                       double spacing, double T, double t0,
                       IntegerVector n_det, NumericVector tt, IntegerVector kk,
                       int init = 1, int n_threads = 0) {
  if (theta.size() != 3) stop("theta must have length 3");
  movescr::Problem P = make_problem(cell_xy, ac_xy, row_ptr, col_idx, w_ptr, w_cell, w_val,
                                    spacing, T, t0, init);
  P.nobs = n_det.size();
  long total = 0;
  for (int i = 0; i < n_det.size(); ++i) {
    if (n_det[i] < 1) stop("every detected individual needs at least one detection");
    total += n_det[i];
  }
  if (tt.size() != total || kk.size() != total) stop("tt and kk must have length sum(n_det)");
  for (int k = 0; k < kk.size(); ++k)
    if (kk[k] < 0 || kk[k] >= P.J) stop("camera index out of range (must be 0-based)");
  if (P.nobs > 0) {
    P.n_det = &n_det[0];
    P.tt = &tt[0];
    P.kk = &kk[0];
  }
  return movescr::nll(P, &theta[0], n_threads);
}

// Probability of at least one detection for each activity-centre point
// [[Rcpp::export(.movescr_pdet_cpp)]]
NumericVector movescr_pdet_cpp(NumericVector theta, NumericMatrix cell_xy, NumericMatrix ac_xy,
                               IntegerVector row_ptr, IntegerVector col_idx,
                               IntegerVector w_ptr, IntegerVector w_cell, NumericVector w_val,
                               double spacing, double T, double t0 = 0.0,
                               int init = 1, int n_threads = 0) {
  if (theta.size() != 3) stop("theta must have length 3");
  movescr::Problem P = make_problem(cell_xy, ac_xy, row_ptr, col_idx, w_ptr, w_cell, w_val,
                                    spacing, T, t0, init);
  std::vector<double> out = movescr::pdet_per_ac(P, &theta[0], n_threads);
  return NumericVector(out.begin(), out.end());
}

// Number of threads OpenMP would use (1 if compiled without OpenMP)
// [[Rcpp::export(.movescr_max_threads)]]
int movescr_max_threads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}
