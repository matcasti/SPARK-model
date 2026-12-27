// EXPERIMENTAL (experiments/xs_level/README.md). Generic linear-Gaussian IPFM filter: latent drives dx = A x dt + dW (intensity W, in units of sig2),
// observation per beat 1 = nu0 * dt + integral over the beat of c'x + jitter (variance lR * gate * dt, in units of sig2); nu0 and sig2 profiled by GLS as in M3.
// Per-beat transition and process covariance of (x, integral) by Van Loan's matrix exponential, cached by beat length (10-microsecond key).
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <unsupported/Eigen/MatrixFunctions>
#include <unordered_map>
using namespace Rcpp; using Eigen::MatrixXd; using Eigen::VectorXd;

struct FQ { MatrixXd F, Q; };
static FQ vanloan(const MatrixXd& A, const MatrixXd& W, const VectorXd& c, double h) {
  const int n = A.rows(), m = n + 1;
  MatrixXd At = MatrixXd::Zero(m, m); At.topLeftCorner(n, n) = A; At.block(n, 0, 1, n) = c.transpose();
  MatrixXd Wt = MatrixXd::Zero(m, m); Wt.topLeftCorner(n, n) = W;
  MatrixXd M = MatrixXd::Zero(2 * m, 2 * m); M.topLeftCorner(m, m) = -At; M.topRightCorner(m, m) = Wt; M.bottomRightCorner(m, m) = At.transpose();
  MatrixXd E = (M * h).exp();
  FQ o; o.F = E.bottomRightCorner(m, m).transpose(); o.Q = o.F * E.topRightCorner(m, m); o.Q = 0.5 * (o.Q + o.Q.transpose());
  o.F.col(n).setZero();                                                           // the integral restarts at every beat
  return o;
}

//' Van Loan moments for tests.
// [[Rcpp::export]]
List gen_moments(Eigen::MatrixXd A, Eigen::MatrixXd W, Eigen::VectorXd c, double h) { FQ o = vanloan(A, W, c, h); return List::create(_["F"] = o.F, _["Q"] = o.Q); }

// [[Rcpp::export]]
List gen_filter(NumericVector dy_, NumericVector gm_, Eigen::MatrixXd A, Eigen::MatrixXd W, Eigen::VectorXd c, Eigen::MatrixXd P0, double lR, double lik_gate_max,
                bool full, double beta_fixed, double sig2_fixed,
                NumericVector a2, Eigen::VectorXd h2, double Ra) {
  const int N = dy_.size(), n = A.rows(), m = n + 1;
  std::unordered_map<long long, FQ> cache;
  VectorXd x0 = VectorXd::Zero(m), x1 = VectorXd::Zero(m); MatrixXd P = MatrixXd::Zero(m, m); P.topLeftCorner(n, n) = P0;
  const bool ch2 = a2.size() == N && h2.size() == n; std::vector<double> S(N), v0(N), v1(N), S2(N, 0.0), e0(N, 0.0), e1(N, 0.0); std::vector<bool> has2(N, false); MatrixXd X0, X1; if (full) { X0.resize(N, n); X1.resize(N, n); }
  for (int k = 0; k < N; ++k) {
    const double dt = dy_[k]; const long long key = llround(dt * 1e5);
    auto it = cache.find(key); if (it == cache.end()) it = cache.emplace(key, vanloan(A, W, c, key * 1e-5)).first;
    const MatrixXd& F = it->second.F; const MatrixXd& Q = it->second.Q;
    const double R = std::min(lR * gm_[k], 1e12) * dt;
    MatrixXd Pp = F * P * F.transpose() + Q; const double Sk = std::max(Pp(n, n) + R, 1e-14); S[k] = Sk; VectorXd K = Pp.col(n) / Sk;
    VectorXd p0 = F * x0, p1 = F * x1; v0[k] = 1.0 - p0(n); v1[k] = dt - p1(n);
    x0 = p0 + K * v0[k]; x1 = p1 + K * v1[k];
    if (full) { X0.row(k) = x0.head(n).transpose(); X1.row(k) = x1.head(n).transpose(); }
    MatrixXd IKH = MatrixXd::Identity(m, m); IKH.col(n) -= K; P = IKH * Pp * IKH.transpose() + K * K.transpose() * R; P = 0.5 * (P + P.transpose());
    if (ch2 && std::isfinite(a2[k])) {                                                // second channel: a2_k = h2'x + noise (variance Ra, units of sig2)
      VectorXd hh = VectorXd::Zero(m); hh.head(n) = h2; const double s2k = std::max(hh.dot(P * hh) + Ra, 1e-14); VectorXd K2 = P * hh / s2k;
      e0[k] = a2[k] - hh.dot(x0); e1[k] = -hh.dot(x1); x0 += K2 * e0[k]; x1 += K2 * e1[k]; S2[k] = s2k; has2[k] = true;
      MatrixXd IK2 = MatrixXd::Identity(m, m) - K2 * hh.transpose(); P = IK2 * P * IK2.transpose() + K2 * K2.transpose() * Ra; P = 0.5 * (P + P.transpose());
      if (full) { X0.row(k) = x0.head(n).transpose(); X1.row(k) = x1.head(n).transpose(); } }
  }
  double beta;
  if (beta_fixed > 0) beta = beta_fixed; else { double a = 0, b = 0; for (int k = 0; k < N; ++k) { a += v1[k] * v1[k] / S[k]; b += v1[k] * v0[k] / S[k]; if (has2[k]) { a += e1[k] * e1[k] / S2[k]; b += e1[k] * e0[k] / S2[k]; } }
    beta = b / a; if (!std::isfinite(beta) || !(beta > 0)) return List::create(_["LL_star"] = R_NegInf, _["nu0"] = NA_REAL, _["sig2"] = NA_REAL); }
  int n_eff = 0; for (int k = 0; k < N; ++k) if (gm_[k] < lik_gate_max) ++n_eff; const bool all = n_eff < 2; if (all) n_eff = N;
  double s2 = 0, sumlogS = 0; std::vector<double> r(N);
  for (int k = 0; k < N; ++k) { r[k] = v0[k] - beta * v1[k]; if (all || gm_[k] < lik_gate_max) { s2 += r[k] * r[k] / S[k]; sumlogS += std::log(S[k]); } }
  int n2 = 0; double ll2 = 0; for (int k = 0; k < N; ++k) if (has2[k]) { const double rr2 = e0[k] - beta * e1[k]; s2 += rr2 * rr2 / S2[k]; sumlogS += std::log(S2[k]); ++n2; }
  const double sig2 = (sig2_fixed > 0) ? sig2_fixed : std::max(s2 / (n_eff + n2), 1e-14);
  const double LL = -0.5 * sumlogS - ((n_eff + n2) / 2.0) * std::log(sig2); (void)ll2;
  List out = List::create(_["LL_star"] = LL, _["nu0"] = beta, _["sig2"] = sig2);
  NumericVector ld(N), zz(N); for (int k = 0; k < N; ++k) { ld[k] = -0.5 * (std::log(2.0 * M_PI * S[k] * sig2) + r[k] * r[k] / (S[k] * sig2)); zz[k] = r[k] / std::sqrt(S[k] * sig2); }
  out["logdens"] = ld; out["std_innov"] = zz;
  if (full) out["X"] = MatrixXd(X0 - beta * X1);
  return out;
}
