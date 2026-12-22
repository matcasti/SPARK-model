// EXPERIMENTAL (experiments/asym/README.md). Interacting-multiple-model (IMM) Kalman filter over a grid of the modulation state P.
// Latent drives dx = A x dt + dW with intensity Wa + e^{P} Wb (qmod) or Wa + Wb; observation per beat k:
//   ipfm = true : y_k = integral over the beat of c'x + noise (variance R0 * gm_k * dt_k, times e^{P} if rmod); y_k = 1 - nu0 * dt_k is built in R;
//   ipfm = false: y_k = c'x(t_k) + noise (variance R0 * gm_k, times e^{P} if rmod); y_k = RR_k - mu or ln RR_k - mu is built in R.
// P = Pv[j] on mode j; the unit OU u behind P is a birth-death chain on G points in [-3, 3] whose transition over a beat is the matrix
// exponential of its generator (eigen-decomposition of the symmetrised generator; beat length rounded to 10 ms for the chain, cached).
// Moments of (x, within-beat integral): closed form when A is diagonal (independent OU drives, exact); otherwise Van Loan's matrix exponential
// on a 2-ms grid of beat lengths, linearly interpolated (cached).
// Optional envelope channel: env_k = env_c + Pv[j] / 2 + noise (SD env_sd), where finite.
// Returns the log likelihood (gated beats out, envelope included), per-beat log density of the beat observation alone, PIT, the predicted
// rate at the end of each beat (IPFM; for the change of variables to RR), filtered state means and, if requested, the smoothed mode probabilities.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <unsupported/Eigen/MatrixFunctions>
#include <unordered_map>
#include <cmath>
using namespace Rcpp; using Eigen::MatrixXd; using Eigen::VectorXd;
typedef Eigen::Matrix<double, Eigen::Dynamic, 1, 0, 5, 1> Vs;                       // small vectors and matrices on the stack (dimension <= 5)
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 5, 5> Ms;

struct FQ { Ms F, Qa, Qb; };
static Ms vl_Q(const MatrixXd& At, const MatrixXd& Wt, double h, Ms& F) {
  const int m = At.rows(); MatrixXd M = MatrixXd::Zero(2 * m, 2 * m); M.topLeftCorner(m, m) = -At; M.topRightCorner(m, m) = Wt; M.bottomRightCorner(m, m) = At.transpose();
  MatrixXd E = (M * h).exp(); MatrixXd Fd = E.bottomRightCorner(m, m).transpose(); MatrixXd Q = Fd * E.topRightCorner(m, m); F = Fd; return Ms(0.5 * (Q + Q.transpose())); }
// Van Loan moments of (x, integral of c'x over the beat) over a step h. The integral restarts at every beat (its column in F is zero).
static FQ moments_vl(const MatrixXd& A, const MatrixXd& Wa, const MatrixXd& Wb, const VectorXd& c, double h) {
  const int n = A.rows(), m = n + 1; MatrixXd At = MatrixXd::Zero(m, m); At.topLeftCorner(n, n) = A; At.block(n, 0, 1, n) = c.transpose();
  MatrixXd W1 = MatrixXd::Zero(m, m), W2 = MatrixXd::Zero(m, m); W1.topLeftCorner(n, n) = Wa; W2.topLeftCorner(n, n) = Wb;
  FQ o; Ms F2; o.Qa = vl_Q(At, W1, h, o.F); o.Qb = vl_Q(At, W2, h, F2); o.F.col(n).setZero(); return o; }
// Closed form for independent OU drives (A diagonal, rates k_i, W diagonal).
static Ms q_closed(const VectorXd& k, const VectorXd& w, const VectorXd& c, double h) {
  const int n = k.size(); Ms Q = Ms::Zero(n + 1, n + 1);
  for (int i = 0; i < n; ++i) { if (w(i) == 0) continue; const double ki = k(i), e1 = -std::expm1(-ki * h), e2 = -std::expm1(-2 * ki * h);
    Q(i, i) = w(i) * e2 / (2 * ki); const double cxi = c(i) * w(i) * e1 * e1 / (2 * ki * ki); Q(i, n) = cxi; Q(n, i) = cxi;
    Q(n, n) += c(i) * c(i) * w(i) / (ki * ki) * (h - 2 * e1 / ki + e2 / (2 * ki)); }
  return Q; }
static FQ moments_closed(const VectorXd& k, const VectorXd& wa, const VectorXd& wb, const VectorXd& c, double h) {
  const int n = k.size(); FQ o; o.F = Ms::Zero(n + 1, n + 1);
  for (int i = 0; i < n; ++i) { o.F(i, i) = std::exp(-k(i) * h); o.F(n, i) = c(i) * (-std::expm1(-k(i) * h)) / k(i); }
  o.Qa = q_closed(k, wa, c, h); o.Qb = q_closed(k, wb, c, h); return o; }
static bool is_diag(const MatrixXd& A) { for (int i = 0; i < A.rows(); ++i) for (int j = 0; j < A.cols(); ++j) if (i != j && A(i, j) != 0) return false; return true; }

struct Moments {
  MatrixXd A, Wa, Wb; VectorXd c, k, wa, wb; bool diag; std::unordered_map<long long, FQ> grid;
  Moments(const MatrixXd& A_, const MatrixXd& Wa_, const MatrixXd& Wb_, const VectorXd& c_) : A(A_), Wa(Wa_), Wb(Wb_), c(c_) {
    diag = is_diag(A) && is_diag(Wa) && is_diag(Wb); if (diag) { k = -A.diagonal(); wa = Wa.diagonal(); wb = Wb.diagonal(); } }
  const FQ& at_grid(long long g) { auto it = grid.find(g); if (it == grid.end()) it = grid.emplace(g, moments_vl(A, Wa, Wb, c, g * 2e-3)).first; return it->second; }
  FQ get(double h) {
    if (diag) return moments_closed(k, wa, wb, c, h);
    const double x = h / 2e-3; const long long g0 = (long long)std::floor(x); const double w = x - g0; const FQ& a = at_grid(g0); const FQ& b = at_grid(g0 + 1);
    FQ o; o.F = (1 - w) * a.F + w * b.F; o.Qa = (1 - w) * a.Qa + w * b.Qa; o.Qb = (1 - w) * a.Qb + w * b.Qb; return o; } };

//' Moments as used by the filter (for checks).
// [[Rcpp::export]]
List asym_moments(Eigen::MatrixXd A, Eigen::MatrixXd Wa, Eigen::MatrixXd Wb, Eigen::VectorXd c, double h, bool vanloan = false) {
  Moments mo(A, Wa, Wb, c); FQ o = vanloan ? moments_vl(A, Wa, Wb, c, h) : mo.get(h);
  return List::create(_["F"] = MatrixXd(o.F), _["Qa"] = MatrixXd(o.Qa), _["Qb"] = MatrixXd(o.Qb)); }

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

//' Transition matrix and stationary distribution of the grid chain (for checks).
// [[Rcpp::export]]
List asym_chain(int G, double tauP, double h) { Chain ch = make_chain(G, tauP); return List::create(_["u"] = ch.u, _["pi"] = ch.pi, _["T"] = chain_T(ch, h)); }

static double lse(const std::vector<double>& a) { double m = -INFINITY; for (double v : a) m = std::max(m, v); if (!std::isfinite(m)) return m; double s = 0; for (double v : a) s += std::exp(v - m); return m + std::log(s); }

// [[Rcpp::export]]
List asym_filter(NumericVector y, NumericVector dt, NumericVector gm, Eigen::MatrixXd A, Eigen::MatrixXd Wa, Eigen::MatrixXd Wb, Eigen::VectorXd c,
                 Eigen::MatrixXd P0a, Eigen::MatrixXd P0b, bool ipfm, double R0, bool qmod, bool rmod, Eigen::VectorXd Pv, double tauP,
                 NumericVector env, double env_c, double env_sd, double nu0, double lik_gate_max, bool full, bool smooth) {
  const int N = y.size(), n = A.rows(), d = ipfm ? n + 1 : n, G = Pv.size();
  if (n > 4) stop("at most 4 latent states");
  Chain ch = make_chain(G, tauP); TCache tc(ch); Moments mo(A, Wa, Wb, c);
  Vs h = Vs::Zero(d); if (ipfm) h(n) = 1.0; else h.head(n) = c;
  VectorXd eP = Pv.array().exp();
  std::vector<Vs> m(G, Vs::Zero(d)), m0(G, Vs::Zero(d)), mp(G, Vs::Zero(d)); std::vector<Ms> P(G, Ms::Zero(d, d)), P0(G, Ms::Zero(d, d));
  for (int j = 0; j < G; ++j) P[j].topLeftCorner(n, n) = P0a + (qmod ? eP(j) : 1.0) * P0b;
  VectorXd mu = ch.pi; const bool has_env = env.size() == N;
  double LL = 0; NumericVector logdens(N), pit(N), rate(N); MatrixXd X; if (full) X.resize(N, n);
  MatrixXd LOGL, ALPHA; if (smooth) { LOGL.resize(N, G); ALPHA.resize(N, G); }
  std::vector<double> lc(G), ll(G), lj(G), cj(G), lemit(G); Vs cs = Vs::Zero(n); for (int i = 0; i < n; ++i) cs(i) = c(i);
  for (int k = 0; k < N; ++k) {
    const double h_dt = dt[k]; const FQ fq = mo.get(h_dt);
    const Ms F = ipfm ? fq.F : Ms(fq.F.topLeftCorner(n, n)), Qa = ipfm ? fq.Qa : Ms(fq.Qa.topLeftCorner(n, n)), Qb = ipfm ? fq.Qb : Ms(fq.Qb.topLeftCorner(n, n));
    const MatrixXd& T = tc.get(h_dt);
    // mixing (IMM): predicted mode probabilities and moment-matched mixed priors per mode
    for (int j = 0; j < G; ++j) { double s = 0; for (int i = 0; i < G; ++i) s += T(i, j) * mu(i); cj[j] = s; }
    for (int j = 0; j < G; ++j) {
      if (cj[j] < 1e-300) { m0[j] = m[j]; P0[j] = P[j]; continue; }
      Vs mm = Vs::Zero(d); double wsum = 0; for (int i = 0; i < G; ++i) { const double w = T(i, j) * mu(i) / cj[j]; if (w < 1e-12) continue; mm.noalias() += w * m[i]; wsum += w; } mm /= wsum;
      Ms PP = Ms::Zero(d, d); for (int i = 0; i < G; ++i) { const double w = T(i, j) * mu(i) / cj[j]; if (w < 1e-12) continue; Vs dd = m[i] - mm; PP.noalias() += (w / wsum) * (P[i] + dd * dd.transpose()); }
      m0[j] = mm; P0[j] = PP; }
    // per-mode prediction and update
    double rpred = 0, pit_k = 0, csum = 0; for (int j = 0; j < G; ++j) csum += cj[j];
    const double Rb = (ipfm ? R0 * std::min(gm[k], 1e12) * h_dt : R0 * std::min(gm[k], 1e12));
    for (int j = 0; j < G; ++j) {
      mp[j].noalias() = F * m0[j]; Ms Pp = F * P0[j] * F.transpose() + Qa + (qmod ? eP(j) : 1.0) * Qb;
      const double R = Rb * (rmod ? eP(j) : 1.0); Vs Ph = Pp * h; const double S = std::max(h.dot(Ph) + R, 1e-300); const double v = y[k] - h.dot(mp[j]);
      ll[j] = -0.5 * (std::log(2 * M_PI * S) + v * v / S); lc[j] = std::log(std::max(cj[j] / csum, 1e-300));
      Vs K = Ph / S; m[j] = mp[j] + K * v; P[j] = Pp - K * K.transpose() * S; P[j] = 0.5 * (P[j] + P[j].transpose());
      const double w = cj[j] / csum; pit_k += w * R::pnorm(v / std::sqrt(S), 0, 1, 1, 0); if (ipfm) rpred += w * (nu0 + cs.dot(mp[j].head(n))); }
    for (int j = 0; j < G; ++j) { lj[j] = lc[j] + ll[j]; lemit[j] = 0; }
    const double lbeat = lse(lj); logdens[k] = lbeat; pit[k] = pit_k; rate[k] = rpred;
    double ljoint = lbeat;
    if (has_env && std::isfinite(env[k])) { for (int j = 0; j < G; ++j) { const double e = env[k] - env_c - 0.5 * Pv(j); lemit[j] = -0.5 * (std::log(2 * M_PI * env_sd * env_sd) + e * e / (env_sd * env_sd)); lj[j] += lemit[j]; } ljoint = lse(lj); }
    if (gm[k] < lik_gate_max) LL += ljoint; else LL += ljoint - lbeat;
    for (int j = 0; j < G; ++j) mu(j) = std::exp(lj[j] - ljoint);
    if (full) { Vs xm = Vs::Zero(n); for (int j = 0; j < G; ++j) xm += mu(j) * m[j].head(n); for (int i = 0; i < n; ++i) X(k, i) = xm(i); }
    if (smooth) for (int j = 0; j < G; ++j) { LOGL(k, j) = ll[j] + lemit[j]; ALPHA(k, j) = mu(j); }
  }
  List out = List::create(_["LL"] = LL, _["logdens"] = logdens, _["pit"] = pit, _["rate"] = rate);
  if (full) out["X"] = X;
  if (smooth) {   // forward-backward on the grid with the IMM's per-mode beat likelihoods
    MatrixXd GAM(N, G); VectorXd beta = VectorXd::Ones(G); GAM.row(N - 1) = ALPHA.row(N - 1);
    for (int k = N - 2; k >= 0; --k) {
      const MatrixXd& T = tc.get(dt[k + 1]);
      const double mx = LOGL.row(k + 1).maxCoeff(); VectorXd e(G); for (int j = 0; j < G; ++j) e(j) = std::exp(LOGL(k + 1, j) - mx) * beta(j);
      beta = T * e; beta /= beta.sum();
      VectorXd g = ALPHA.row(k).transpose().cwiseProduct(beta); GAM.row(k) = (g / g.sum()).transpose(); }
    out["gamma"] = GAM; }
  return out;
}
