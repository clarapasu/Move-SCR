// =============================================================================
// CT-SCR likelihood (Borchers et al., 2014), used for comparison with Move-SCR
// Clara Panchaud
//
// Continuous-time SCR with a half-normal hazard of detection at camera k for
// an individual with activity centre s:
//   h_k(s) = h0 exp{-||x_k - s||^2 / (2 sigma^2)}.
// Detections of an individual form a Poisson process with constant rate, so
// that, given s,
//   f(w | s) = exp{-T H(s)} prod_j h_{k_j}(s),   H(s) = sum_k h_k(s),
// and the probability of at least one detection is 1 - exp{-T H(s)}.
// The likelihood is integrated over activity centres on a mesh of points and
// conditioned on detection.
// =============================================================================

#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// Half-normal hazard; theta = c(log h0, log sigma^2)
static inline double halfnormal(double kx, double ky, double h0, double sigma2, double sx, double sy) {
  return h0 * std::exp(-0.5 * ((kx - sx) * (kx - sx) + (ky - sy) * (ky - sy)) / sigma2);
}

// Negative log-likelihood of CT-SCR.
// theta: c(log h0, log sigma^2); traps: K x 2 camera coordinates; n_det:
// detections per individual; tt: detection times (by individual, in time
// order); kk: camera of each detection (0-based); mesh: activity-centre points;
// T: survey length (the survey starts at time 0).
// [[Rcpp::export(.ctscr_nll_cpp)]]
double ctscr_nll_cpp(NumericVector theta, NumericMatrix traps, IntegerVector n_det,
                     NumericVector tt, IntegerVector kk, NumericMatrix mesh, double T) {
  const double h0 = std::exp(theta[0]), sigma2 = std::exp(theta[1]);
  const int D = mesh.nrow(), K = traps.nrow(), n = n_det.size();

  // Total hazard H(s) at each mesh point and probability of detection
  std::vector<double> H(D, 0.0);
  double pdet_sum = 0.0;
  for (int a = 0; a < D; ++a) {
    for (int k = 0; k < K; ++k) H[a] += halfnormal(traps(k, 0), traps(k, 1), h0, sigma2, mesh(a, 0), mesh(a, 1));
    pdet_sum += 1.0 - std::exp(-T * H[a]);
  }

  // Detection histories
  double ll = 0.0;
  long off = 0;
  for (int i = 0; i < n; ++i) {
    const int J = n_det[i];
    double Li = 0.0;
    for (int a = 0; a < D; ++a) {
      const double sx = mesh(a, 0), sy = mesh(a, 1);
      double tprev = 0.0, L = 1.0;
      for (int j = 0; j < J; ++j) {
        const double t = tt[off + j];
        const int k = kk[off + j];
        L *= std::exp(-(t - tprev) * H[a]);  // no detection between detections
        L *= halfnormal(traps(k, 0), traps(k, 1), h0, sigma2, sx, sy);
        tprev = t;
      }
      L *= std::exp(-(T - tprev) * H[a]);  // no detection until the end of the survey
      Li += L;
    }
    ll += std::log(Li);
    off += J;
  }
  // The 1/D quadrature weights cancel between the two terms
  return -(ll - n * std::log(pdet_sum));
}
