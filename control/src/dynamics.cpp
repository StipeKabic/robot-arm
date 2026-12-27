#include "kr12/dynamics.hpp"
namespace kr12 {
using namespace param;
static void newtonEuler(double m, const Vec3& c0, const double* I0, const Chain& ch, int j, Vec3 o, Vec3 a, Vec3 w, Vec3 wd, Vec3& F, Vec3& N) {
  const Vec3 r = ch.p[j] + ch.R[j] * c0 - o; const Vec3 f = (a + cross(wd, r) + cross(w, cross(w, r))) * m; const Mat3 Rt = transpose(ch.R[j]); const Vec3 wl = Rt * w, al = Rt * wd;
  auto I = [&](Vec3 v) { return Vec3{I0[0] * v.x + I0[3] * v.y + I0[4] * v.z, I0[3] * v.x + I0[1] * v.y + I0[5] * v.z, I0[4] * v.x + I0[5] * v.y + I0[2] * v.z}; };
  F = F + f; N = N + ch.R[j] * (I(al) + cross(wl, I(wl))) + cross(r, f); }
Joints inverseDynamics(const Joints& q, const Joints& qd, const Joints& qdd, const Payload& pl, double g) {
  const Chain ch = chain(q); Vec3 ax[6], o[6], F[6], N[6], w, wd, a{0, 0, g}, op; Mat3 R; Vec3 p;
  for (int j = 0; j < 6; ++j) { ax[j] = R * kAxis[j]; o[j] = p + R * kPoint[j]; const Vec3 d = o[j] - op; a = a + cross(wd, d) + cross(w, cross(w, d)); wd = wd + ax[j] * qdd[j] + cross(w, ax[j] * qd[j]); w = w + ax[j] * qd[j];
    newtonEuler(kBody[j].m, kBody[j].c, kBody[j].I, ch, j, o[j], a, w, wd, F[j], N[j]); if (j == 5 && pl.m > 0) newtonEuler(pl.m, pl.c, pl.I, ch, j, o[j], a, w, wd, F[j], N[j]); op = o[j]; R = ch.R[j]; p = ch.p[j]; }
  Joints t{}; Vec3 f, m; for (int j = 5; j >= 0; --j) { if (j < 5) m = m + cross(o[j + 1] - o[j], f); m = m + N[j]; f = f + F[j]; t[j] = dot(m, ax[j]); } return t; }
Joints motorTorque(const Joints& q, const Joints& qd, const Joints& qdd, const Payload& pl) { Joints t = inverseDynamics(q, qd, qdd, pl); for (int j = 0; j < 6; ++j) { const double T = t[j] + kJr[j] * qdd[j]; t[j] = std::fabs(qd[j]) < 1e-6 ? T / kRatio[j] : T * qd[j] >= 0 ? T / (kRatio[j] * kEta[j]) : T * kEta[j] / kRatio[j]; } return t; }
bool estimatePayload(const Joints& q, const Joints& motor, const Payload& pl, double& mass) {
  const Joints z{}; Payload none = pl, unit = pl; none.m = 0; unit.m = 1; const Joints t0 = inverseDynamics(q, z, z, none), t1 = inverseDynamics(q, z, z, unit); double num = 0, den = 0;
  for (int j = 1; j < 3; ++j) { const double g = t1[j] - t0[j]; num += g * (motor[j] * kRatio[j] - t0[j]); den += g * g; }
  if (den < 64) return false;
  mass = num / den; return true; }
}  // namespace kr12
