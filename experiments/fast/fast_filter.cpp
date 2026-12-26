// EXPERIMENTAL (README.md). The likelihood of `combined` (M3 plus an optional respiratory oscillator) at several parameter points in ONE pass.
//
// It is the filter of candidates/modes_filter.cpp, rearranged:
//   * L parameter points ("lanes") advance together over the beats, so the cost of reading the recording is shared;
//   * the exact moments of a beat depend only on its length, so they are computed once per DISTINCT RR interval (a table);
//   * nu0 and sigma^2 never enter the recursion: a pass returns four sums from which the likelihood follows for any nu0 and sigma^2;
//   * lanes 2..L can be small steps from lane 1: the same pass then gives the gradient and the expected curvature (Fisher information);
//   * a filter can be stopped and resumed (`state`), so a recording that grows needs only its new beats.
//
// State [x_p, x_s, z1, z2]; the phase accumulated in a beat is c'x + noise. Variances are in units of sigma^2.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cstring>
#include <vector>
using namespace Rcpp;

template <int L> using Lanes = Eigen::Array<double, L, 1>;

// Columns of the matrix of points: kp, ks, lp, lR, and the oscillator's alpha, omega, lo
enum { KP, KS, LP, LR, ALPHA, OMEGA, LO };

// ---- Exact moments over a beat of length h: state, and integral of the state -------------------------------------
template <int L> struct Drive { Lanes<L> decay, phi, q_state, q_cross, q_integral; };

template <int L> static Drive<L> drive_moments(const Lanes<L>& k, double h, const Lanes<L>& V) {
  const Lanes<L> x = k * h, s2 = 2.0 * k * V;
  Drive<L> d; d.decay = (-x).exp();
  if (x.maxCoeff() < 1e-3) {                                     // series: the exact expressions lose digits for a very slow drive
    d.phi        = h * (1.0 - x / 2.0 + x.square() / 6.0);
    d.q_state    = s2 * h * (1.0 - x + 2.0 * x.square() / 3.0);
    d.q_cross    = s2 * h * h * (0.5 - x / 2.0 + 7.0 * x.square() / 24.0);
    d.q_integral = s2 * h * h * h * (1.0 / 3.0 - x / 4.0 + 7.0 * x.square() / 60.0);
  } else {
    const Lanes<L> gone = 1.0 - d.decay;
    d.phi        = gone / k;
    d.q_state    = V * gone * (1.0 + d.decay);
    d.q_cross    = V * gone.square() / k;
    d.q_integral = V * (2.0 * x - 3.0 + 4.0 * d.decay - d.decay.square()) / k.square();
  }
  return d;
}

template <int L> struct Oscillator { Lanes<L> a, b, c1, c2, q_state, q1, q2, q_integral; };   // rotation [a -b; b a], phase weights c1, c2

template <int L> static Oscillator<L> oscillator_moments(const Lanes<L>& alpha, const Lanes<L>& omega, double h, const Lanes<L>& V) {
  const Lanes<L> decay = (-alpha * h).exp(), c = (omega * h).cos(), s = (omega * h).sin();
  const Lanes<L> norm = alpha.square() + omega.square(), base = (1.0 - decay.square()) / (2.0 * alpha), s2 = 4.0 * alpha * V;
  Oscillator<L> o; o.a = decay * c; o.b = decay * s;
  const Lanes<L> g_re = (alpha * (1.0 - o.a) + omega * o.b) / norm, g_im = (omega * (1.0 - o.a) - alpha * o.b) / norm;   // g = (e^(lambda h) - 1) / lambda
  const Lanes<L> d = base - g_re;
  o.c1 = -g_re; o.c2 = g_im;
  o.q_state    = s2 * base / 2.0;
  o.q1         = -s2 * (omega * g_im - alpha * d) / norm / 2.0;           // - Re, Im of s2 (base - g) / conj(lambda), halved
  o.q2         = -s2 * (alpha * g_im + omega * d) / norm / 2.0;
  o.q_integral = s2 / norm * (base - 2.0 * g_re + h) / 2.0;
  return o;
}

// ---- The filter: one beat at a time, L points at once ------------------------------------------------------------------
template <int L> struct Beat { Drive<L> p, s; Oscillator<L> o; };

template <int L, bool OSC> struct Filter {
  typedef Lanes<L> A;
  A pp, ps, ss, p1, p2, s1, s2, z11, z12, z22;       // covariance of the state
  A m[4], w[4];                                       // the state is m - nu0 w
  A phase, S, inverse, v0, vv, Kp, Ks, K1, K2;        // of the last beat: variance of the phase without and with noise, innovation v0 - nu0 vv, gains

  Filter(const Eigen::Array<double, L, 7>& P) {
    pp = P.col(LP); ss.setOnes(); z11 = z22 = P.col(LO); ps.setZero(); p1.setZero(); p2.setZero(); s1.setZero(); s2.setZero(); z12.setZero();
    for (int i = 0; i < 4; ++i) { m[i].setZero(); w[i].setZero(); }
    K1.setZero(); K2.setZero();
  }

  // `scale` multiplies the noise of the drives and of the oscillator in this beat
  inline void advance(const Beat<L>& b, double h, const A& noise, double scale = 1) {
    const Drive<L>& p = b.p; const Drive<L>& s = b.s; const Oscillator<L>& o = b.o;

    // Covariance of each state with the phase of the beat, and variance of that phase
    const A c0 = -p.phi, c1 = s.phi;
    A gp = pp * c0 + ps * c1, gs = ps * c0 + ss * c1, g1, g2;
    v0 = 1.0 - (c0 * m[0] + c1 * m[1]); vv = h - (c0 * w[0] + c1 * w[1]);
    if (OSC) {
      gp += p1 * o.c1 + p2 * o.c2; gs += s1 * o.c1 + s2 * o.c2;
      g1 = p1 * c0 + s1 * c1 + z11 * o.c1 + z12 * o.c2; g2 = p2 * c0 + s2 * c1 + z12 * o.c1 + z22 * o.c2;
      phase = gp * c0 + gs * c1 + g1 * o.c1 + g2 * o.c2 + scale * (p.q_integral + s.q_integral + o.q_integral);
      v0 -= o.c1 * m[2] + o.c2 * m[3]; vv -= o.c1 * w[2] + o.c2 * w[3];
    } else phase = gp * c0 + gs * c1 + scale * (p.q_integral + s.q_integral);
    S = phase + noise; inverse = S.inverse();

    // Prediction to the end of the beat, and update with its phase
    gp = p.decay * gp - scale * p.q_cross; gs = s.decay * gs + scale * s.q_cross;
    Kp = gp * inverse; Ks = gs * inverse;
    pp = p.decay.square() * pp + scale * p.q_state - gp * Kp;
    ps = p.decay * s.decay * ps - gp * Ks;
    ss = s.decay.square() * ss + scale * s.q_state - gs * Ks;
    m[0] = p.decay * m[0] + Kp * v0; m[1] = s.decay * m[1] + Ks * v0;
    w[0] = p.decay * w[0] + Kp * vv; w[1] = s.decay * w[1] + Ks * vv;
    if (!OSC) return;
    const A f1 = o.a * g1 - o.b * g2 + scale * o.q1, f2 = o.b * g1 + o.a * g2 + scale * o.q2; K1 = f1 * inverse; K2 = f2 * inverse;
    const A t1 = o.a * p1 - o.b * p2, t2 = o.b * p1 + o.a * p2, u1 = o.a * s1 - o.b * s2, u2 = o.b * s1 + o.a * s2;
    p1 = p.decay * t1 - gp * K1; p2 = p.decay * t2 - gp * K2; s1 = s.decay * u1 - gs * K1; s2 = s.decay * u2 - gs * K2;
    const A r11 = o.a * z11 - o.b * z12, r12 = o.a * z12 - o.b * z22, r21 = o.b * z11 + o.a * z12, r22 = o.b * z12 + o.a * z22;
    z11 = r11 * o.a - r12 * o.b + scale * o.q_state - f1 * K1; z12 = r11 * o.b + r12 * o.a - f1 * K2; z22 = r21 * o.b + r22 * o.a + scale * o.q_state - f2 * K2;
    const A m1 = o.a * m[2] - o.b * m[3] + K1 * v0, w1 = o.a * w[2] - o.b * w[3] + K1 * vv;
    m[3] = o.b * m[2] + o.a * m[3] + K2 * v0; w[3] = o.b * w[2] + o.a * w[3] + K2 * vv; m[2] = m1; w[2] = w1;
  }
};

//' The moments of each distinct RR interval
template <int L, bool OSC>
static std::vector<Beat<L>, Eigen::aligned_allocator<Beat<L>>> beat_table(const NumericVector& distinct, const Eigen::Array<double, L, 7>& P) {
  std::vector<Beat<L>, Eigen::aligned_allocator<Beat<L>>> table(distinct.size());
  const Lanes<L> one = Lanes<L>::Ones();
  for (int u = 0; u < distinct.size(); ++u) {
    table[u].p = drive_moments<L>(P.col(KP), distinct[u], P.col(LP)); table[u].s = drive_moments<L>(P.col(KS), distinct[u], one);
    if (OSC) table[u].o = oscillator_moments<L>(P.col(ALPHA), P.col(OMEGA), distinct[u], P.col(LO));
  }
  return table;
}

// A filter as a vector of numbers, to stop it and resume it later
template <class T> static NumericVector save(const T& x) { NumericVector out(sizeof(T) / sizeof(double)); std::memcpy(&out[0], &x, sizeof(T)); return out; }
template <class T> static void restore(T& x, const NumericVector& from) { if (from.size()) std::memcpy(&x, &from[0], sizeof(T)); }


// ---- The likelihood ------------------------------------------------------------------------------------------------------
// sums:   per lane, over the beats used: log S, v0^2 / S, v0 vv / S, vv^2 / S, where the innovation is v = v0 - nu0 vv
// fisher: with steps of size `step` in lanes 2..L, the expected curvature for (the L - 1 stepped parameters, ln sigma^2, nu0)
template <int L, bool OSC>
static List run(const NumericVector& rr, const IntegerVector& which, const NumericVector& distinct, const NumericVector& gate, double gate_max,
                const NumericMatrix& points, double nu0, double sig2, double step, const NumericVector& state) {
  typedef Lanes<L> A;
  const int n = points.nrow(); NumericMatrix sums(n, 4); NumericVector stopped;
  Eigen::Matrix<double, L + 1, 1> dv, ds; Eigen::Matrix<double, L + 1, L + 1> fisher; fisher.setZero(); dv.setZero(); ds.setZero(); ds(L - 1) = 1;

  for (int from = 0; from < n; from += L) {
    Eigen::Array<double, L, 7> P;
    for (int i = 0; i < L; ++i) for (int j = 0; j < 7; ++j) P(i, j) = points(std::min(from + i, n - 1), j);
    const auto table = beat_table<L, OSC>(distinct, P); const A lR = P.col(LR);
    Filter<L, OSC> f(P); restore(f, state);
    A total[4]; for (int j = 0; j < 4; ++j) total[j].setZero();

    for (int k = 0; k < rr.size(); ++k) {
      f.advance(table[which[k] - 1], rr[k], (lR * gate[k]).min(1e12) * rr[k]);
      if (gate[k] >= gate_max) continue;
      total[0] += f.S.log(); total[1] += f.v0.square() * f.inverse; total[2] += f.v0 * f.vv * f.inverse; total[3] += f.vv.square() * f.inverse;
      if (step <= 0) continue;
      const A v = f.v0 - nu0 * f.vv; const double root = std::sqrt(f.inverse(0) / sig2);
      dv.template head<L - 1>() = (v.template tail<L - 1>() - v(0)).matrix() * (root / step); dv(L) = -f.vv(0) * root;
      ds.template head<L - 1>() = (f.S.template tail<L - 1>() * f.inverse(0) - 1.0).matrix() / step;
      fisher.noalias() += dv * dv.transpose() + 0.5 * ds * ds.transpose();
    }
    for (int i = 0; i < L && from + i < n; ++i) for (int j = 0; j < 4; ++j) sums(from + i, j) = total[j](i);
    if (n <= L) stopped = save(f);
  }
  return List::create(_["sums"] = sums, _["fisher"] = wrap(Eigen::MatrixXd(fisher)), _["state"] = stopped);
}

//' @param which, distinct  the RR intervals as positions in the vector of distinct values
//' @param points           one row per parameter point: kp, ks, lp, lR, alpha, omega, lo (lo = 0 in the first row: no oscillator)
//' @param step             0: only the sums. Otherwise rows 2, 3, ... are steps of this size from row 1, in one parameter each
//' @param state            empty, or the state that a previous call returned (at most 4 or 6 points): `rr` are then the beats that follow
// [[Rcpp::export]]
List fast_filter(NumericVector rr, IntegerVector which, NumericVector distinct, NumericVector gate, double gate_max, NumericMatrix points,
                 double nu0, double sig2, double step, NumericVector state) {
  return points(0, LO) > 0 ? run<6, true>(rr, which, distinct, gate, gate_max, points, nu0, sig2, step, state)
                           : run<4, false>(rr, which, distinct, gate, gate_max, points, nu0, sig2, step, state);
}


// ---- States and predictions of `combined` ---------------------------------------------------------------------------------
// Two filters with the same parameters: the plain one gives the states; the one with the adaptive noise scale gives the prediction of each beat,
// corrected with the histogram of the previous ones (`recalibrate`). Everything a beat needs comes from the previous beat.
// sums: over the beats so far, their number, v0^2 / S, v0 vv / S and vv^2 / S of the plain filter: with them nu0 and sigma^2 can be updated at any beat.
static const int BINS_ = 10;
struct Predictor { Filter<1, true> plain, scaled; double weight; double hits[BINS_]; double sums[4]; };

// [[Rcpp::export]]
List fast_predict(NumericVector rr, IntegerVector which, NumericVector distinct, NumericVector gate, double gate_max, double fit_gate_max, NumericVector point, double nu0, double sig2,
                  double half_life, double prior_beats, NumericVector state) {
  Eigen::Array<double, 1, 7> P; for (int j = 0; j < 7; ++j) P(0, j) = point[j];
  if (P(0, ALPHA) <= 0) P(0, ALPHA) = 1;                             // without oscillator: any damping, with variance 0
  const auto table = beat_table<1, true>(distinct, P);
  Predictor x = {Filter<1, true>(P), Filter<1, true>(P), 1.0, {}, {}}; std::fill(x.hits, x.hits + BINS_, prior_beats); restore(x, state);
  const int n = rr.size(); const double keep = std::pow(0.5, 1 / half_life), lR = P(0, LR), extreme = R::qnorm(1e-12, 0, 1, 0, 0);
  NumericVector logdens(n), pit(n), x_p(n), x_s(n), v_p(n), v_s(n);

  for (int k = 0; k < n; ++k) {
    const double h = rr[k]; const Beat<1>& b = table[which[k] - 1]; Lanes<1> noise; noise(0) = std::min(lR * gate[k], 1e12) * h;
    Filter<1, true>& f = x.plain; f.advance(b, h, noise);
    x_p[k] = f.m[0](0) + f.m[2](0) - nu0 * (f.w[0](0) + f.w[2](0)); v_p[k] = sig2 * (f.pp(0) + f.z11(0) + 2 * f.p1(0));
    x_s[k] = f.m[1](0) - nu0 * f.w[1](0);                           v_s[k] = sig2 * f.ss(0);
    double z = (f.v0(0) - nu0 * f.vv(0)) / std::sqrt(sig2 * (f.phase(0) + lR * h));
    if (gate[k] < fit_gate_max) { x.sums[0] += 1; x.sums[1] += f.v0(0) * f.v0(0) / f.S(0); x.sums[2] += f.v0(0) * f.vv(0) / f.S(0); x.sums[3] += f.vv(0) * f.vv(0) / f.S(0); }

    Filter<1, true>& g = x.scaled; g.advance(b, h, noise, std::min(std::max(x.weight, 0.2), 5.0));
    const double v = g.v0(0) - nu0 * g.vv(0), S = sig2 * g.S(0);
    const double fast = g.m[0](0) + g.m[2](0) - nu0 * (g.w[0](0) + g.w[2](0)) - (g.Kp(0) + g.K1(0)) * v, slow = g.m[1](0) - nu0 * g.w[1](0) - g.Ks(0) * v;
    const double below = R::pnorm(v / std::sqrt(sig2 * (g.phase(0) + lR * h)), 0, 1, 0, 0) * BINS_;

    const int bin = std::min((int)below, BINS_ - 1); double before = 0, all = 0;
    for (int j = 0; j < BINS_; ++j) { all += x.hits[j]; if (j < bin) before += x.hits[j]; }
    const double share = x.hits[bin] / all;
    logdens[k] = -0.5 * (std::log(2 * M_PI * S) + v * v / S) + std::log(std::max(nu0 - fast + slow, 0.05)) + std::log(share * BINS_);
    pit[k] = before / all + share * (below - bin);

    // What the next beat needs from this one
    const bool usable = gate[k] < gate_max; z = std::min(std::max(z, -extreme), extreme);
    x.weight = (1 - keep) * (usable && std::isfinite(z) ? z * z : 1) + keep * x.weight; x.hits[bin] += usable;
  }
  return List::create(_["logdens"] = logdens, _["pit"] = pit, _["x_p"] = x_p, _["x_s"] = x_s, _["v_p"] = v_p, _["v_s"] = v_s, _["state"] = save(x),
                      _["sums"] = NumericVector(x.sums, x.sums + 4));
}
