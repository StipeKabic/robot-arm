#include "kr12/trajectory.hpp"
namespace kr12 {
using namespace param;
void SCurve::integrate(double tj, double ta, double tv) { const double h[7] = {tj, ta, tj, tv, tj, ta, tj}, sg[7] = {1, 0, -1, 0, -1, 0, 1}; s_[0] = v_[0] = a_[0] = t_[0] = 0;
  for (int i = 0; i < 7; ++i) { const double x = h_[i] = h[i], J = sg[i] * j_; s_[i + 1] = s_[i] + v_[i] * x + a_[i] * x * x / 2 + J * x * x * x / 6; v_[i + 1] = v_[i] + a_[i] * x + J * x * x / 2; a_[i + 1] = a_[i] + J * x; t_[i + 1] = t_[i] + x; } T_ = t_[7]; k_ = 1; }
void SCurve::plan(double v, double a, double j) { j_ = j; double tj, ta; if (v * j < a * a) { tj = std::sqrt(v / j); ta = 0; } else { tj = a / j; ta = v / a - a / j; }
  const double d = v * (2 * tj + ta); if (d <= 1) { integrate(tj, ta, (1 - d) / v); return; }
  if (2 * a * a * a / (j * j) <= 1) { tj = a / j; ta = (-3 * tj + std::sqrt(tj * tj + 4 / a)) / 2; integrate(tj, std::fmax(ta, 0), 0); return; }
  integrate(std::cbrt(1 / (2 * j)), 0, 0); }
void SCurve::stretch(double k) { k_ *= k; T_ = t_[7] * k_; }
void SCurve::eval(double t, double& s, double& sd, double& sdd) const { static constexpr double sg[7] = {1, 0, -1, 0, -1, 0, 1}; const double u = std::fmin(std::fmax(t / k_, 0), t_[7]); int i = 0; while (i < 6 && u > t_[i + 1]) ++i;
  const double x = u - t_[i], J = sg[i] * j_; s = s_[i] + v_[i] * x + a_[i] * x * x / 2 + J * x * x * x / 6; sd = (v_[i] + a_[i] * x + J * x * x / 2) / k_; sdd = (a_[i] + J * x) / (k_ * k_); if (t >= T_) { s = 1; sd = sdd = 0; } }
bool Motion::joints(double s, const Joints& ref, Joints& q) const { if (kind_ == Kind::Ptp) { for (int j = 0; j < 6; ++j) q[j] = a_[j] + s * (b_[j] - a_[j]); return true; }
  Pose t{p0_.R, p0_.p + dp_ * s}; if (ang_ > 1e-12) t.R = axisAngle(dr_ * (1 / ang_), ang_ * s) * p0_.R; return inverseNearest(t, ref, q); }
bool Motion::eval(double t, Setpoint& o) const { double s, sd, sdd; law_.eval(t, s, sd, sdd);
  if (kind_ == Kind::Ptp) { for (int j = 0; j < 6; ++j) { const double d = b_[j] - a_[j]; o.q[j] = a_[j] + s * d; o.qd[j] = sd * d; o.qdd[j] = sdd * d; } return true; }
  // straight line: dq/ds and d2q/ds2 by central differences on the closed-form inverse, h chosen for 1e-8 rad truncation
  const double h = 2e-4, sc = std::fmin(std::fmax(s, h), 1 - h); Joints q, qe, qm, qp; if (t <= 0) seed_ = a_; if (!joints(sc, seed_, q) || !joints(s, q, qe) || !joints(sc - h, q, qm) || !joints(sc + h, q, qp)) return false; seed_ = q;
  for (int j = 0; j < 6; ++j) { const double d1 = (qp[j] - qm[j]) / (2 * h), d2 = (qp[j] - 2 * q[j] + qm[j]) / (h * h); o.q[j] = qe[j]; o.qd[j] = d1 * sd; o.qdd[j] = d1 * sdd + d2 * sd * sd; } return true; }
PlanError Motion::limitTorque(const Payload& pl) { constexpr int N = 200; double k = 1; const Joints z{}; Setpoint sp;
  // time stretching by k scales speed by 1/k and dynamic torque by 1/k^2; gravity stays
  for (int pass = 0; pass < 2; ++pass) { k = 1; for (int i = 0; i <= N; ++i) { if (!eval(law_.duration() * i / N, sp)) return PlanError::NoSolution; const Joints g = inverseDynamics(sp.q, z, z, pl), t = inverseDynamics(sp.q, sp.qd, sp.qdd, pl);
      for (int j = 0; j < 6; ++j) { const double lim = kTauPeak[j] * kRatio[j] * kEta[j] * .95, dyn = t[j] - g[j] + kJr[j] * sp.qdd[j]; if (std::fabs(g[j]) > lim) return PlanError::TorqueLimit; const double room = dyn > 0 ? lim - g[j] : lim + g[j]; if (std::fabs(dyn) > room) k = std::fmax(k, std::sqrt(std::fabs(dyn) / room));
        k = std::fmax(k, std::fabs(sp.qd[j]) / kQdMax[j] * (1 - 1e-9)); if (kind_ == Kind::Lin) k = std::fmax(k, std::sqrt(std::fabs(sp.qdd[j]) / (2 * kQddMax[j]))); } } if (k > 1) law_.stretch(k * 1.001); }
  return PlanError::None; }
PlanError Motion::ptp(const Joints& a, const Joints& b, double vs, double as, const Payload& pl) { if (!insideLimits(a, -1e-6) || !insideLimits(b, -1e-9)) return PlanError::OutOfLimits; kind_ = Kind::Ptp; a_ = a; b_ = b; double v = 1e9, ac = 1e9;
  for (int j = 0; j < 6; ++j) { const double d = std::fmax(std::fabs(b[j] - a[j]), 1e-9); v = std::fmin(v, vs * kQdMax[j] / d); ac = std::fmin(ac, as * kQddMax[j] / d); } law_.plan(v, ac, ac / kJerkTime); return limitTorque(pl); }
PlanError Motion::lin(const Joints& a, const Pose& b, double v, double w, double acc, const Payload& pl) { if (!insideLimits(a, -1e-6)) return PlanError::OutOfLimits; kind_ = Kind::Lin; a_ = seed_ = a; p0_ = forward(a); dp_ = b.p - p0_.p; dr_ = rotationVector(b.R * transpose(p0_.R)); len_ = norm(dp_); ang_ = norm(dr_);
  Joints q = a, qn; constexpr int N = 400; double r = 0; for (int i = 0; i <= N; ++i) { if (!joints(double(i) / N, q, qn)) return PlanError::NoSolution; for (int j = 0; j < 6; ++j) { const double d = std::fabs(qn[j] - q[j]); if (d > .35) return PlanError::BranchChange; r = std::fmax(r, d * N / kQdMax[j]); } q = qn; } b_ = q;
  double vm = 1 / std::fmax(r, 1e-6); if (len_ > 1e-9) vm = std::fmin(vm, v / len_); if (ang_ > 1e-9) vm = std::fmin(vm, w / ang_); double am = len_ > 1e-9 ? acc / len_ : 4 * w / std::fmax(ang_, 1e-9); law_.plan(vm, am, am / kJerkTime); seed_ = a_; const PlanError e = limitTorque(pl); seed_ = a_; return e; }
}  // namespace kr12
