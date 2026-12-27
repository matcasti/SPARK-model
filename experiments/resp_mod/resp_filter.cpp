// EXPERIMENTAL (experiments/resp_mod/README.md). IMM Kalman filter for M3 with measured respiration and a modulation grid.
// State z = [x_s, x_p, beta_1..beta_L, I]: x_s, x_p independent OUs (rates ks, kp; noise intensities 2 ks s2 and 2 kp vz); beta static respiratory
// coefficients (prior N(0, sb2)); I the integral of (x_s - x_p) over the beat, restarted at every beat.
// Observation per beat k: y_k = 1 - nu0 RR_k = I + g_j X_k beta + noise (variance R0 gm_k RR_k), X_k the per-beat lagged respiratory integrals.
// Mode j of the grid (unit OU u, time constant tauP; P_j = Pv[j]): qmod multiplies x_p's noise by e^{P_j}; gmod sets g_j = e^{P_j / 2} (otherwise 1).
// Returns LL (gated beats out), per-beat log density, PIT, predicted rate at the beat (nu0 + x_s - x_p + g X beta / RR), filtered x_s and x_p, the
// filtered mean of beta at the last beat and, if asked, the smoothed mode probabilities.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <unordered_map>
#include <cmath>
using namespace Rcpp; using Eigen::MatrixXd; using Eigen::VectorXd;
typedef Eigen::Matrix<double, Eigen::Dynamic, 1, 0, 12, 1> Vs;
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 12, 12> Ms;

// Closed-form moments of (x_s, x_p, integral of x_s - x_p) over h for independent OUs: F (3x3, integral row restarts), Q for x_s noise and for x_p noise.
static void ou_moments(double ks, double kp, double wa, double wb, double h, Eigen::Matrix3d& F, Eigen::Matrix3d& Qa, Eigen::Matrix3d& Qb) {
  const double k[2] = {ks, kp}, c[2] = {1.0, -1.0}; F.setZero(); Qa.setZero(); Qb.setZero();
  for (int i = 0; i < 2; ++i) {
    const double e1 = -std::expm1(-k[i] * h), e2 = -std::expm1(-2 * k[i] * h); F(i, i) = std::exp(-k[i] * h); F(2, i) = c[i] * e1 / k[i];
    Eigen::Matrix3d& Q = (i == 0) ? Qa : Qb; const double w = (i == 0) ? wa : wb;
    Q(i, i) = w * e2 / (2 * k[i]); const double cx = c[i] * w * e1 * e1 / (2 * k[i] * k[i]); Q(i, 2) = cx; Q(2, i) = cx;
    Q(2, 2) = c[i] * c[i] * w / (k[i] * k[i]) * (h - 2 * e1 / k[i] + e2 / (2 * k[i])); } }

struct Chain { int G; VectorXd u, pi, sq; MatrixXd V; VectorXd lam; };
static Chain make_chain(int G, double tauP) {
  Chain ch; ch.G = G; ch.u = VectorXd::LinSpaced(G, -3.0, 3.0); if (G == 1) { ch.u(0) = 0; ch.pi = VectorXd::Ones(1); ch.sq = ch.pi; ch.V = MatrixXd::Ones(1, 1); ch.lam = VectorXd::Zero(1); return ch; }
  const double hgrid = 6.0 / (G - 1), D = 1.0 / tauP; VectorXd up(G), dn(G);
  for (int i = 0; i < G; ++i) { const double mu = -ch.u(i) / tauP; up(i) = (i < G - 1) ? D / (hgrid * hgrid) + mu / (2 * hgrid) : 0.0; dn(i) = (i > 0) ? D / (hgrid * hgrid) - mu / (2 * hgrid) : 0.0; }
  ch.pi.resize(G); ch.pi(0) = 1.0; for (int i = 0; i < G - 1; ++i) ch.pi(i + 1) = ch.pi(i) * up(i) / dn(i + 1); ch.pi /= ch.pi.sum(); ch.sq = ch.pi.array().sqrt();
  MatrixXd S = MatrixXd::Zero(G, G);
  for (int i = 0; i < G; ++i) { S(i, i) = -(up(i) + dn(i)); if (i < G - 1) { const double v = up(i) * ch.sq(i) / ch.sq(i + 1); S(i, i + 1) = v; S(i + 1, i) = v; } }
  Eigen::SelfAdjointEigenSolver<MatrixXd> es(S); ch.V = es.eigenvectors(); ch.lam = es.eigenvalues(); return ch; }
static MatrixXd chain_T(const Chain& ch, double h) {
  if (ch.G == 1) return MatrixXd::Ones(1, 1);
  VectorXd e = (ch.lam * h).array().exp(); MatrixXd T = ch.V * e.asDiagonal() * ch.V.transpose();
  for (int i = 0; i < ch.G; ++i) for (int j = 0; j < ch.G; ++j) T(i, j) = std::max(T(i, j) * ch.sq(j) / ch.sq(i), 0.0);
  for (int i = 0; i < ch.G; ++i) T.row(i) /= T.row(i).sum(); return T; }
struct TCache { const Chain& ch; std::unordered_map<long long, MatrixXd> c; TCache(const Chain& ch_) : ch(ch_) {}
  const MatrixXd& get(double h) { const long long k = std::max(llround(h * 100), 1LL); auto it = c.find(k); if (it == c.end()) it = c.emplace(k, chain_T(ch, k * 1e-2)).first; return it->second; } };
static double lse(const std::vector<double>& a) { double m = -INFINITY; for (double v : a) m = std::max(m, v); if (!std::isfinite(m)) return m; double s = 0; for (double v : a) s += std::exp(v - m); return m + std::log(s); }

// [[Rcpp::export]]
List resp_filter(NumericVector y, NumericVector dt, NumericVector gm, NumericMatrix X, double ks, double kp, double s2, double vz, double R0, double sb2,
                 Eigen::VectorXd Pv, double tauP, bool qmod, bool gmod, double nu0, double lik_gate_max, bool full, bool smooth) {
  const int N = y.size(), L = X.ncol(), d = 2 + L + 1, iI = 2 + L, G = Pv.size();
  if (d > 12) stop("at most 9 respiratory lags");
  Chain ch = make_chain(G, tauP); TCache tc(ch);
  const double wa = 2 * ks * s2, wb = 2 * kp * vz;
  VectorXd eP = Pv.array().exp(), gf(G); for (int j = 0; j < G; ++j) gf(j) = gmod ? std::exp(0.5 * Pv(j)) : 1.0;
  std::vector<Vs> m(G, Vs::Zero(d)); std::vector<Ms> P(G, Ms::Zero(d, d)); std::vector<Vs> m0(G); std::vector<Ms> P0(G);
  for (int j = 0; j < G; ++j) { P[j](0, 0) = s2; P[j](1, 1) = vz * (qmod ? eP(j) : 1.0); for (int l = 0; l < L; ++l) P[j](2 + l, 2 + l) = sb2; }
  VectorXd mu = ch.pi; double LL = 0; NumericVector logdens(N), pit(N), rate(N); MatrixXd Xs; if (full) Xs.resize(N, 2);
  MatrixXd Beff; if (full) Beff = MatrixXd::Zero(N, L);                                          // filtered effective coefficients E[g_j beta]
  MatrixXd LOGL, ALPHA; if (smooth) { LOGL.resize(N, G); ALPHA.resize(N, G); }
  std::vector<double> lc(G), ll(G), lj(G), cmix(G); Eigen::Matrix3d F3, Qa3, Qb3;
  for (int k = 0; k < N; ++k) {
    const double h = dt[k]; ou_moments(ks, kp, wa, wb, h, F3, Qa3, Qb3); const MatrixXd& T = tc.get(h);
    Ms F = Ms::Identity(d, d), Qa = Ms::Zero(d, d), Qb = Ms::Zero(d, d); const int ix[3] = {0, 1, iI};
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) { F(ix[a], ix[b]) = F3(a, b); Qa(ix[a], ix[b]) = Qa3(a, b); Qb(ix[a], ix[b]) = Qb3(a, b); }
    F(iI, iI) = 0.0;                                                                                 // the integral restarts at each beat
    for (int j = 0; j < G; ++j) { double s = 0; for (int i = 0; i < G; ++i) s += T(i, j) * mu(i); cmix[j] = s; }
    for (int j = 0; j < G; ++j) {
      if (cmix[j] < 1e-300) { m0[j] = m[j]; P0[j] = P[j]; continue; }
      Vs mm = Vs::Zero(d); double ws = 0; for (int i = 0; i < G; ++i) { const double w = T(i, j) * mu(i) / cmix[j]; if (w < 1e-12) continue; mm.noalias() += w * m[i]; ws += w; } mm /= ws;
      Ms PP = Ms::Zero(d, d); for (int i = 0; i < G; ++i) { const double w = T(i, j) * mu(i) / cmix[j]; if (w < 1e-12) continue; Vs dd = m[i] - mm; PP.noalias() += (w / ws) * (P[i] + dd * dd.transpose()); }
      m0[j] = mm; P0[j] = PP; }
    double csum = 0, pit_k = 0, rpred = 0; for (int j = 0; j < G; ++j) csum += cmix[j];
    const double R = R0 * std::min(gm[k], 1e12) * h;
    for (int j = 0; j < G; ++j) {
      Vs mp = F * m0[j]; Ms Pp = F * P0[j] * F.transpose() + Qa + (qmod ? eP(j) : 1.0) * Qb;
      Vs hv = Vs::Zero(d); hv(iI) = 1.0; double xb = 0; for (int l = 0; l < L; ++l) { hv(2 + l) = gf(j) * X(k, l); xb += hv(2 + l) * mp(2 + l); }
      Vs Ph = Pp * hv; const double S = std::max(hv.dot(Ph) + R, 1e-300), v = y[k] - hv.dot(mp);
      ll[j] = -0.5 * (std::log(2 * M_PI * S) + v * v / S); lc[j] = std::log(std::max(cmix[j] / csum, 1e-300));
      Vs K = Ph / S; m[j] = mp + K * v; P[j] = Pp - K * K.transpose() * S; P[j] = 0.5 * (P[j] + P[j].transpose());
      const double w = cmix[j] / csum; pit_k += w * R::pnorm(v / std::sqrt(S), 0, 1, 1, 0); rpred += w * (nu0 + mp(0) - mp(1) + xb / h); }
    for (int j = 0; j < G; ++j) lj[j] = lc[j] + ll[j];
    const double lb = lse(lj); logdens[k] = lb; pit[k] = pit_k; rate[k] = rpred; if (gm[k] < lik_gate_max) LL += lb;
    for (int j = 0; j < G; ++j) mu(j) = std::exp(lj[j] - lb);
    if (full) { Vs xm = Vs::Zero(d); for (int j = 0; j < G; ++j) xm += mu(j) * m[j]; Xs(k, 0) = xm(0); Xs(k, 1) = xm(1);
      for (int j = 0; j < G; ++j) for (int l = 0; l < L; ++l) Beff(k, l) += mu(j) * gf(j) * m[j](2 + l); }
    if (smooth) for (int j = 0; j < G; ++j) { LOGL(k, j) = ll[j]; ALPHA(k, j) = mu(j); }
  }
  Vs xm = Vs::Zero(d); for (int j = 0; j < G; ++j) xm += mu(j) * m[j];
  List out = List::create(_["LL"] = LL, _["logdens"] = logdens, _["pit"] = pit, _["rate"] = rate, _["beta"] = VectorXd(xm.segment(2, L)));
  if (full) { out["X"] = Xs; out["Beff"] = Beff; }
  if (smooth) {
    MatrixXd GAM(N, G); VectorXd beta = VectorXd::Ones(G); GAM.row(N - 1) = ALPHA.row(N - 1);
    for (int k = N - 2; k >= 0; --k) { const MatrixXd& T = tc.get(dt[k + 1]);
      const double mx = LOGL.row(k + 1).maxCoeff(); VectorXd e(G); for (int j = 0; j < G; ++j) e(j) = std::exp(LOGL(k + 1, j) - mx) * beta(j);
      beta = T * e; beta /= beta.sum(); VectorXd g = ALPHA.row(k).transpose().cwiseProduct(beta); GAM.row(k) = (g / g.sum()).transpose(); }
    out["gamma"] = GAM; }
  return out;
}
