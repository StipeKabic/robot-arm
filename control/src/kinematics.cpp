#include "kr12/kinematics.hpp"
namespace kr12 {
using namespace param;
Chain chain(const Joints& q) { Chain c; Mat3 R; Vec3 p;
  for (int j = 0; j < 6; ++j) { const Mat3 Rj = axisAngle(kAxis[j], q[j]); p = p + R * (kPoint[j] - Rj * kPoint[j]); R = R * Rj; c.R[j] = R; c.p[j] = p; } return c; }
Pose forward(const Joints& q) { const Chain c = chain(q); return {c.R[5], c.p[5] + c.R[5] * kFlange}; }
void jacobian(const Joints& q, double J[6][6]) { const Chain c = chain(q); const Vec3 e = c.p[5] + c.R[5] * kFlange; Mat3 R; Vec3 p;
  for (int j = 0; j < 6; ++j) { const Vec3 w = R * kAxis[j], v = cross(w, e - (p + R * kPoint[j])); for (int i = 0; i < 3; ++i) { J[i][j] = v[i]; J[i + 3][j] = w[i]; } R = c.R[j]; p = c.p[j]; } }
bool insideLimits(const Joints& q, double m) { for (int j = 0; j < 6; ++j) if (!(q[j] >= kQMin[j] + m && q[j] <= kQMax[j] - m)) return false; return true; }
static bool wrap(Joints& q) { for (int j = 0; j < 6; ++j) { bool ok = false; for (int k : {0, 1, -1}) { const double v = q[j] + 2 * kPi * k; if (v >= kQMin[j] - 1e-9 && v <= kQMax[j] + 1e-9) { q[j] = v; ok = true; break; } } if (!ok) return false; } return true; }
IkResult inverse(const Pose& t) { IkResult r; const Vec3 w = t.p - t.R * Vec3{D6, 0, 0}; const double rad = std::hypot(w.x, w.y), a0 = rad > 1e-9 ? std::atan2(w.y, w.x) : 0, h = w.z - H2;
  double c3 = (rad * rad + h * h - A2 * A2 - D4 * D4) / (2 * A2 * D4); if (std::fabs(c3) > 1 + 1e-9) return r; c3 = std::fmin(1, std::fmax(-1, c3));
  for (int s1 = 0; s1 < 2; ++s1) { const double q1 = s1 ? std::atan2(std::sin(a0 + kPi), std::cos(a0 + kPi)) : a0, rr = s1 ? -rad : rad;
    for (int s3 = 0; s3 < 2; ++s3) { const double q3 = (s3 ? -1 : 1) * std::acos(c3), q2 = std::atan2(h, rr) - std::atan2(D4 * std::sin(q3), A2 + D4 * std::cos(q3));
      const Mat3 W = transpose(axisAngle(kAxis[0], q1) * axisAngle(kAxis[1], q2 + q3)) * t.R; const double c5 = std::fmin(1, std::fmax(-1, W.m[0][0]));
      for (int s5 = 0; s5 < 2; ++s5) { const double q5 = (s5 ? -1 : 1) * std::acos(c5), s = std::sin(q5); double q4 = 0, q6;
        if (std::fabs(s) < 1e-9) q6 = std::atan2(W.m[2][1], W.m[1][1]); else { q4 = std::atan2(-W.m[1][0] / s, W.m[2][0] / s); q6 = std::atan2(-W.m[0][1] / s, -W.m[0][2] / s); }
        Joints q{q1, q2, q3, q4, q5, q6}; if (wrap(q)) r.q[r.n++] = q; } } }
  return r; }
bool inverseNearest(const Pose& t, const Joints& ref, Joints& out) { const IkResult r = inverse(t); double best = 1e300; bool ok = false;
  for (int i = 0; i < r.n; ++i) { double c = 0; for (int j = 0; j < 6; ++j) { const double d = (r.q[i][j] - ref[j]) / kQdMax[j]; c += d * d; } if (c < best) { best = c; out = r.q[i]; ok = true; } } return ok; }
}  // namespace kr12
