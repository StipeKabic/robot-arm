#include "kr12/collision.hpp"
#include "kr12/capsules.gen.hpp"
namespace kr12 {
static double clamp01(double x) { return std::fmin(1, std::fmax(0, x)); }
/// Squared distance of two segments (Ericson, Real-Time Collision Detection, 5.1.9).
static double segment2(Vec3 p1, Vec3 q1, Vec3 p2, Vec3 q2) { const Vec3 d1 = q1 - p1, d2 = q2 - p2, r = p1 - p2; const double a = dot(d1, d1), e = dot(d2, d2), f = dot(d2, r); double s = 0, t = 0; constexpr double z = 1e-12;
  if (a > z && e <= z) s = clamp01(-dot(d1, r) / a);
  else if (a <= z && e > z) t = clamp01(f / e);
  else if (a > z && e > z) { const double c = dot(d1, r), b = dot(d1, d2), D = a * e - b * b; if (D > z) s = clamp01((b * f - c * e) / D); t = (b * s + f) / e; if (t < 0) { t = 0; s = clamp01(-c / a); } else if (t > 1) { t = 1; s = clamp01((b - c) / a); } }
  const Vec3 w = p1 + d1 * s - p2 - d2 * t; return dot(w, w); }
/// Pairs of the wrist that depend on two joints only (3-5 on J4, J5 and 4-6 on J5, J6). The hull model of the CAD finds no contact for them anywhere in the joint range (validation/workspace.py),
/// and the round capsule ends would report less than the real gap. They are left out. Repeat the workspace study if the camera is larger than the 300 x 220 x 220 mm box.
static bool freePair(int a, int b) { return (a == 3 && b == 5) || (a == 4 && b == 6); }
double clearance(const Joints& q, double stopBelow) { constexpr int N = sizeof(param::kCapsule) / sizeof(param::Capsule); Vec3 A[N], B[N]; const Chain c = chain(q); double m = 9;
  for (int i = 0; i < N; ++i) { const auto& k = param::kCapsule[i]; if (k.body == 0) { A[i] = k.a; B[i] = k.b; } else { A[i] = c.R[k.body - 1] * k.a + c.p[k.body - 1]; B[i] = c.R[k.body - 1] * k.b + c.p[k.body - 1]; if (k.body >= 2) { m = std::fmin(m, std::fmin(A[i].z, B[i].z) - k.r - param::kFloor); if (m < stopBelow) return m; } } }
  for (int i = 0; i < N; ++i) for (int j = N - 1; j > i && param::kCapsule[j].body - param::kCapsule[i].body >= 2; --j) { if (freePair(param::kCapsule[i].body, param::kCapsule[j].body)) continue; const double R = param::kCapsule[i].r + param::kCapsule[j].r, d2 = segment2(A[i], B[i], A[j], B[j]), L = m + R; if (L > 0 && d2 < L * L) { m = std::sqrt(d2) - R; if (m < stopBelow) return m; } }
  return m; }
bool pathClear(const Motion& m, double margin) { Setpoint s; const double T = m.duration(); double v = 0; constexpr double reach[6] = {2.4, 2.4, 1.5, .5, .5, .35};
  for (int i = 0; i <= 100; ++i) { if (!m.eval(T * i / 100, s)) return false; double u = 0; for (int j = 0; j < 6; ++j) u += std::fabs(s.qd[j]) * reach[j]; v = std::fmax(v, u); }
  const int n = int(std::ceil(v * T / .018)) + 1; for (int i = 0; i <= n; ++i) if (!m.eval(T * i / n, s) || clearance(s.q, margin) < margin) return false;
  return true; }
}  // namespace kr12
