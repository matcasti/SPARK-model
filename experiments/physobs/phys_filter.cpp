// EXPERIMENTAL (experiments/physobs/README.md). Generalised IMM Kalman filter for M3 with physiologically motivated observation models, and a
// simulator from fitted parameters. Derived from experiments/asym/asym_filter.cpp.
// Latent drives dx = A x dt + dW, intensity Wa + e^{P_j} Wb (qmod) or Wa + Wb; augmented with the integral I of the beat.
// Per beat k (interval dt_k), M sub-steps; on sub-step j the integral accumulates (cint + (Zw_j - 1) cvag)'x (PRC; M = 1 otherwise).
// Observation: y_k = iscale_k * I + hend'x(t_k) - c_bil * x_is * x_ip (linearised at the predicted mean) + off_j + noise,
//   off_j = Mv_j * dt_k (mv_int) or Mv_j; noise variance R0 * gm_k * (dt_k if rdt).
// Direction-switched dynamics (KIN): A = Alist[2 * (vagal rising) + (sympathetic rising)], the signs taken from the filtered mean at the beat start.
// Known input (BARO): x += Bin * u_k at the start of beat k.
// Mode grid (SHOT, as in asym): P_j = Pv_j, a birth-death chain approximating a unit OU of time constant tauP.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <unsupported/Eigen/MatrixFunctions>
#include <unordered_map>
#include <cmath>
using namespace Rcpp; using Eigen::MatrixXd; using Eigen::VectorXd;
typedef Eigen::Matrix<double, Eigen::Dynamic, 1, 0, 7, 1> Vs;
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 7, 7> Ms;

struct FQ { Ms F, Qa, Qb; };
static Ms vl_Q(const MatrixXd& At, const MatrixXd& Wt, double h, Ms& F) {
  const int m = At.rows(); MatrixXd M = MatrixXd::Zero(2 * m, 2 * m); M.topLeftCorner(m, m) = -At; M.topRightCorner(m, m) = Wt; M.bottomRightCorner(m, m) = At.transpose();
  MatrixXd E = (M * h).exp(); MatrixXd Fd = E.bottomRightCorner(m, m).transpose(); MatrixXd Q = Fd * E.topRightCorner(m, m); F = Fd; return Ms(0.5 * (Q + Q.transpose())); }
// Van Loan on a short step (|A| h0 <= 0.5, numerically safe for stiff A), then doubling: F(2h) = F(h)^2, Q(2h) = Q(h) + F(h) Q(h) F(h)'.
static FQ moments_vl(const MatrixXd& A, const MatrixXd& Wa, const MatrixXd& Wb, const VectorXd& c, double h) {
  const int n = A.rows(), m = n + 1; MatrixXd At = MatrixXd::Zero(m, m); At.topLeftCorner(n, n) = A; At.block(n, 0, 1, n) = c.transpose();
  MatrixXd W1 = MatrixXd::Zero(m, m), W2 = MatrixXd::Zero(m, m); W1.topLeftCorner(n, n) = Wa; W2.topLeftCorner(n, n) = Wb;
  const double nrm = A.cwiseAbs().rowwise().sum().maxCoeff(); int k = 0; while (nrm * h / std::pow(2.0, k) > 0.5 && k < 40) ++k;
  const double h0 = h / std::pow(2.0, k);
  FQ o; Ms F2; o.Qa = vl_Q(At, W1, h0, o.F); o.Qb = vl_Q(At, W2, h0, F2);                  // F(n, n) = 1: the integral carries over
  for (int i = 0; i < k; ++i) { Ms Ft = o.F.transpose(); o.Qa = o.Qa + o.F * o.Qa * Ft; o.Qb = o.Qb + o.F * o.Qb * Ft; o.F = o.F * o.F; }
  o.Qa = 0.5 * (o.Qa + o.Qa.transpose()); o.Qb = 0.5 * (o.Qb + o.Qb.transpose()); return o; }
static Ms q_closed(const VectorXd& k, const VectorXd& w, const VectorXd& c, double h) {
  const int n = k.size(); Ms Q = Ms::Zero(n + 1, n + 1);
  for (int i = 0; i < n; ++i) { if (w(i) == 0) continue; const double ki = k(i), e1 = -std::expm1(-ki * h), e2 = -std::expm1(-2 * ki * h);
    Q(i, i) = w(i) * e2 / (2 * ki); const double cxi = c(i) * w(i) * e1 * e1 / (2 * ki * ki); Q(i, n) = cxi; Q(n, i) = cxi;
    Q(n, n) += c(i) * c(i) * w(i) / (ki * ki) * (h - 2 * e1 / ki + e2 / (2 * ki)); }
  return Q; }
static FQ moments_closed(const VectorXd& k, const VectorXd& wa, const VectorXd& wb, const VectorXd& c, double h) {
  const int n = k.size(); FQ o; o.F = Ms::Zero(n + 1, n + 1); o.F(n, n) = 1.0;
  for (int i = 0; i < n; ++i) { o.F(i, i) = std::exp(-k(i) * h); o.F(n, i) = c(i) * (-std::expm1(-k(i) * h)) / k(i); }
  o.Qa = q_closed(k, wa, c, h); o.Qb = q_closed(k, wb, c, h); return o; }
static bool is_diag(const MatrixXd& A) { for (int i = 0; i < A.rows(); ++i) for (int j = 0; j < A.cols(); ++j) if (i != j && A(i, j) != 0) return false; return true; }

struct Moments {
  MatrixXd A, Wa, Wb; VectorXd c, k, wa, wb; bool diag; double step; std::unordered_map<long long, FQ> grid;
  Moments(const MatrixXd& A_, const MatrixXd& Wa_, const MatrixXd& Wb_, const VectorXd& c_, double step_) : A(A_), Wa(Wa_), Wb(Wb_), c(c_), step(step_) {
    diag = is_diag(A) && is_diag(Wa) && is_diag(Wb); if (diag) { k = -A.diagonal(); wa = Wa.diagonal(); wb = Wb.diagonal(); } }
  const FQ& at_grid(long long g) { auto it = grid.find(g); if (it == grid.end()) it = grid.emplace(g, moments_vl(A, Wa, Wb, c, g * step)).first; return it->second; }
  FQ get(double h, const VectorXd& cj) {
    if (diag) return moments_closed(k, wa, wb, cj, h);
    const double x = h / step; const long long g0 = (long long)std::floor(x); const double w = x - g0; const FQ& a = at_grid(g0); const FQ& b = at_grid(g0 + 1);
    FQ o; o.F = (1 - w) * a.F + w * b.F; o.Qa = (1 - w) * a.Qa + w * b.Qa; o.Qb = (1 - w) * a.Qb + w * b.Qb; return o; } };

//' Moments as used by the filter (for checks): F, Qa, Qb of (x, integral of c'x) over h.
// [[Rcpp::export]]
List phys_moments(Eigen::MatrixXd A, Eigen::MatrixXd Wa, Eigen::MatrixXd Wb, Eigen::VectorXd c, double h, bool vanloan = false, double step = 2e-3) {
  Moments mo(A, Wa, Wb, c, step); FQ o = vanloan ? moments_vl(A, Wa, Wb, c, h) : mo.get(h, c);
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
static double lse(const std::vector<double>& a) { double m = -INFINITY; for (double v : a) m = std::max(m, v); if (!std::isfinite(m)) return m; double s = 0; for (double v : a) s += std::exp(v - m); return m + std::log(s); }

// [[Rcpp::export]]
List phys_filter(NumericVector y, NumericVector dt, NumericVector gm, List Alist, Eigen::MatrixXd Wa, Eigen::MatrixXd Wb,
                 Eigen::VectorXd cint, Eigen::VectorXd cvag, Eigen::VectorXd Zw, Eigen::VectorXd hend, NumericVector iscale,
                 double c_bil, int bil_is, int bil_ip, IntegerVector dir_v, IntegerVector dir_s, Eigen::VectorXd Bin, NumericVector u,
                 Eigen::MatrixXd P0a, Eigen::MatrixXd P0b, double R0, bool rdt, bool qmod, Eigen::VectorXd Pv, Eigen::VectorXd Mv, bool mv_int, double tauP,
                 Eigen::VectorXd crate, double nu0, double lik_gate_max, double vl_step, bool full, bool smooth) {
  const int N = y.size(), n = Wa.rows(), d = n + 1, G = Pv.size(), M = Zw.size(), nA = Alist.size();
  if (n > 6) stop("at most 6 latent states");
  if (nA != 1 && nA != 4) stop("Alist must have 1 or 4 matrices");
  if (nA > 1 && M > 1) stop("sub-steps need a single A");
  std::vector<Moments> mos; for (int a = 0; a < nA; ++a) mos.emplace_back(as<MatrixXd>(Alist[a]), Wa, Wb, cint, vl_step);
  Chain ch = make_chain(G, tauP); TCache tc(ch);
  const bool use_dir = nA == 4, has_bil = c_bil != 0.0, has_in = Bin.cwiseAbs().sum() > 0;
  VectorXd eP = Pv.array().exp();
  std::vector<VectorXd> cj(M); for (int j = 0; j < M; ++j) cj[j] = cint + (Zw(j) - 1.0) * cvag;
  std::vector<Vs> m(G, Vs::Zero(d)), m0(G, Vs::Zero(d)), mp(G, Vs::Zero(d)); std::vector<Ms> P(G, Ms::Zero(d, d)), P0(G, Ms::Zero(d, d));
  for (int j = 0; j < G; ++j) P[j].topLeftCorner(n, n) = P0a + (qmod ? eP(j) : 1.0) * P0b;
  VectorXd mu = ch.pi;
  double LL = 0; NumericVector logdens(N), pit(N), rate(N), off(N); MatrixXd X; if (full) X.resize(N, n);
  MatrixXd LOGL, ALPHA; if (smooth) { LOGL.resize(N, G); ALPHA.resize(N, G); }
  std::vector<double> lc(G), ll(G), lj(G), cmix(G);
  for (int k = 0; k < N; ++k) {
    const double h_dt = dt[k], hs = h_dt / M; const MatrixXd& T = tc.get(h_dt);
    // direction of the effectors (KIN) from the filtered mean at the beat start
    int ia = 0;
    if (use_dir) { Vs xm = Vs::Zero(d); for (int j = 0; j < G; ++j) xm += mu(j) * m[j];
      if (dir_v[0] >= 0) ia += 2 * (xm(dir_v[0]) - xm(dir_v[1]) > 0); if (dir_s[0] >= 0) ia += (xm(dir_s[0]) - xm(dir_s[1]) > 0); }
    std::vector<FQ> fq(M); for (int j = 0; j < M; ++j) fq[j] = mos[ia].get(hs, cj[j]);
    for (int j = 0; j < G; ++j) { double s = 0; for (int i = 0; i < G; ++i) s += T(i, j) * mu(i); cmix[j] = s; }
    for (int j = 0; j < G; ++j) {
      if (cmix[j] < 1e-300) { m0[j] = m[j]; P0[j] = P[j]; continue; }
      Vs mm = Vs::Zero(d); double wsum = 0; for (int i = 0; i < G; ++i) { const double w = T(i, j) * mu(i) / cmix[j]; if (w < 1e-12) continue; mm.noalias() += w * m[i]; wsum += w; } mm /= wsum;
      Ms PP = Ms::Zero(d, d); for (int i = 0; i < G; ++i) { const double w = T(i, j) * mu(i) / cmix[j]; if (w < 1e-12) continue; Vs dd = m[i] - mm; PP.noalias() += (w / wsum) * (P[i] + dd * dd.transpose()); }
      m0[j] = mm; P0[j] = PP; }
    double rpred = 0, pit_k = 0, csum = 0, offk = 0; for (int j = 0; j < G; ++j) csum += cmix[j];
    const double R = R0 * std::min(gm[k], 1e12) * (rdt ? h_dt : 1.0);
    for (int j = 0; j < G; ++j) {
      Vs mj = m0[j]; Ms Pj = P0[j];
      if (has_in) for (int i = 0; i < n; ++i) mj(i) += Bin(i) * u[k];
      mj(n) = 0; Pj.row(n).setZero(); Pj.col(n).setZero();                                    // the integral restarts at each beat
      const double qf = qmod ? eP(j) : 1.0;
      for (int s = 0; s < M; ++s) { mj = fq[s].F * mj; Pj = fq[s].F * Pj * fq[s].F.transpose() + fq[s].Qa + qf * fq[s].Qb; }
      mp[j] = mj;
      Vs h = Vs::Zero(d); for (int i = 0; i < n; ++i) h(i) = hend(i); h(n) = iscale[k];
      double c0 = (mv_int ? Mv(j) * h_dt : Mv(j));
      if (has_bil) { const double ms = mj(bil_is), mpv = mj(bil_ip); h(bil_is) += -c_bil * mpv; h(bil_ip) += -c_bil * ms; c0 += c_bil * ms * mpv; }
      Vs Ph = Pj * h; const double S = std::max(h.dot(Ph) + R, 1e-300); const double v = y[k] - h.dot(mj) - c0;
      ll[j] = -0.5 * (std::log(2 * M_PI * S) + v * v / S); lc[j] = std::log(std::max(cmix[j] / csum, 1e-300));
      Vs K = Ph / S; m[j] = mj + K * v; P[j] = Pj - K * K.transpose() * S; P[j] = 0.5 * (P[j] + P[j].transpose());
      const double w = cmix[j] / csum; pit_k += w * R::pnorm(v / std::sqrt(S), 0, 1, 1, 0);
      double cr = nu0 + Mv(j); for (int i = 0; i < n; ++i) cr += crate(i) * mj(i); rpred += w * cr; }
    for (int j = 0; j < G; ++j) lj[j] = lc[j] + ll[j];
    const double lbeat = lse(lj); logdens[k] = lbeat; pit[k] = pit_k; rate[k] = rpred;
    if (gm[k] < lik_gate_max) LL += lbeat;
    for (int j = 0; j < G; ++j) { mu(j) = std::exp(lj[j] - lbeat); offk += mu(j) * Mv(j); }
    off[k] = offk;
    if (full) { Vs xm = Vs::Zero(d); for (int j = 0; j < G; ++j) xm += mu(j) * m[j]; for (int i = 0; i < n; ++i) X(k, i) = xm(i); }
    if (smooth) for (int j = 0; j < G; ++j) { LOGL(k, j) = ll[j]; ALPHA(k, j) = mu(j); }
  }
  List out = List::create(_["LL"] = LL, _["logdens"] = logdens, _["pit"] = pit, _["rate"] = rate, _["off"] = off);
  if (full) out["X"] = X;
  if (smooth) {
    MatrixXd GAM(N, G); VectorXd beta = VectorXd::Ones(G); GAM.row(N - 1) = ALPHA.row(N - 1);
    for (int k = N - 2; k >= 0; --k) { const MatrixXd& T = tc.get(dt[k + 1]);
      const double mx = LOGL.row(k + 1).maxCoeff(); VectorXd e(G); for (int j = 0; j < G; ++j) e(j) = std::exp(LOGL(k + 1, j) - mx) * beta(j);
      beta = T * e; beta /= beta.sum(); VectorXd g = ALPHA.row(k).transpose().cwiseProduct(beta); GAM.row(k) = (g / g.sum()).transpose(); }
    out["gamma"] = GAM; }
  return out;
}

//' Simulate RR from fitted parameters (Euler-Maruyama at step h; burn-in discarded). Rate = nu0 + c(phi)'x + offset (log = false) or
//' exp(nu0 + c'x - c_bil x_is x_ip) (log = true), c(phi) = cint + (Z(phi) - 1) cvag with Z(phi) = 1 + z1 cos 2 pi phi + z2 sin 2 pi phi;
//' a beat fires when the phase reaches 1 - hend'x + threshold noise (variance thr_var * RR if thr_dt, else thr_var); Bin * (RR_last - rbar)
//' is added at each beat; A switched by direction (4 matrices) as in the filter; SHOT: unit OU u (tauT), P = sT u - sT^2/2 scales the
//' noise of state ip_shot by e^P and adds -V0 (e^P - 1) to the rate.
// [[Rcpp::export]]
NumericVector phys_sim(double dur, double h, double burn, List Alist, Eigen::VectorXd W, Eigen::VectorXd cint, Eigen::VectorXd cvag, double z1, double z2,
                       Eigen::VectorXd hend, double nu0, bool logr, double c_bil, int bil_is, int bil_ip, IntegerVector dir_v, IntegerVector dir_s,
                       Eigen::VectorXd Bin, double rbar, double thr_var, bool thr_dt, double tauT, double sT, double V0, int ip_shot, int seed) {
  Rcpp::Environment base("package:base"); Rcpp::Function setseed = base["set.seed"]; setseed(seed);
  const int n = W.size(), nA = Alist.size(); std::vector<MatrixXd> As; for (int a = 0; a < nA; ++a) As.push_back(as<MatrixXd>(Alist[a]));
  VectorXd x = VectorXd::Zero(n), sq = W.cwiseSqrt() * std::sqrt(h); double uu = R::rnorm(0, 1), phase = 0, last = -burn, rr_last = rbar;
  const double au = std::exp(-h / std::max(tauT, 1e-6)), su = std::sqrt(1 - au * au);
  double thr = 1 + R::rnorm(0, std::sqrt(thr_var * (thr_dt ? rbar : 1.0)));
  std::vector<double> out; const long long steps = (long long)std::ceil((dur + burn) / h);
  for (long long s = 0; s < steps; ++s) {
    const double t = -burn + s * h;
    int ia = 0; if (nA == 4) { if (dir_v[0] >= 0) ia += 2 * (x(dir_v[0]) - x(dir_v[1]) > 0); if (dir_s[0] >= 0) ia += (x(dir_s[0]) - x(dir_s[1]) > 0); }
    const double P = sT * uu - sT * sT / 2, eP = std::exp(P);
    VectorXd dW(n); for (int i = 0; i < n; ++i) dW(i) = R::rnorm(0, 1) * sq(i) * ((ip_shot == i && sT > 0) ? std::exp(P / 2) : 1.0);
    const double phi = std::min(phase, 1.0); const double Z = 1 + z1 * std::cos(2 * M_PI * phi) + z2 * std::sin(2 * M_PI * phi);
    double r; if (logr) { r = std::exp(nu0 + cint.dot(x) - c_bil * x(bil_is) * x(bil_ip)); } else { r = nu0 + cint.dot(x) + (Z - 1) * cvag.dot(x) - V0 * (eP - 1); }
    phase += std::max(r, 0.05) * h;
    x = x + As[ia] * x * h + dW; uu = au * uu + su * R::rnorm(0, 1);
    if (phase >= thr - hend.dot(x)) { const double tb = t + h; const double rr = tb - last; if (last > -burn && tb > 0) out.push_back(rr);
      last = tb; rr_last = rr; phase = 0; x += Bin * (rr_last - rbar);
      thr = 1 + R::rnorm(0, std::sqrt(thr_var * (thr_dt ? rr : 1.0))); }
  }
  return wrap(out);
}
