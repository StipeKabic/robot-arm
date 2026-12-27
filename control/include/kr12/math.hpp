#pragma once
// Fixed-size linear algebra for the real-time core. No heap, no exceptions.
#include <cmath>
#include <array>
namespace kr12 {
constexpr double kPi = 3.14159265358979323846;
struct Vec3 { double x{0}, y{0}, z{0};
  constexpr double operator[](int i) const { return i == 0 ? x : i == 1 ? y : z; } };
constexpr Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
constexpr Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
constexpr Vec3 operator*(Vec3 a, double k) { return {a.x * k, a.y * k, a.z * k}; }
constexpr double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
constexpr Vec3 cross(Vec3 a, Vec3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double norm(Vec3 a) { return std::sqrt(dot(a, a)); }
struct Mat3 { double m[3][3]{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; };
inline Vec3 operator*(const Mat3& A, Vec3 v) { return {A.m[0][0] * v.x + A.m[0][1] * v.y + A.m[0][2] * v.z, A.m[1][0] * v.x + A.m[1][1] * v.y + A.m[1][2] * v.z, A.m[2][0] * v.x + A.m[2][1] * v.y + A.m[2][2] * v.z}; }
inline Mat3 operator*(const Mat3& A, const Mat3& B) { Mat3 C; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { double s = 0; for (int k = 0; k < 3; ++k) s += A.m[i][k] * B.m[k][j]; C.m[i][j] = s; } return C; }
inline Mat3 transpose(const Mat3& A) { Mat3 C; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C.m[i][j] = A.m[j][i]; return C; }
/// Rotation about a unit axis (Rodrigues).
inline Mat3 axisAngle(Vec3 w, double q) { const double c = std::cos(q), s = std::sin(q), v = 1 - c; Mat3 R;
  R.m[0][0] = c + v * w.x * w.x; R.m[0][1] = v * w.x * w.y - s * w.z; R.m[0][2] = v * w.x * w.z + s * w.y;
  R.m[1][0] = v * w.x * w.y + s * w.z; R.m[1][1] = c + v * w.y * w.y; R.m[1][2] = v * w.y * w.z - s * w.x;
  R.m[2][0] = v * w.x * w.z - s * w.y; R.m[2][1] = v * w.y * w.z + s * w.x; R.m[2][2] = c + v * w.z * w.z; return R; }
/// Rotation vector (axis times angle) of R, valid up to 180 degrees.
inline Vec3 rotationVector(const Mat3& R) {
  const double c = std::fmin(1, std::fmax(-1, (R.m[0][0] + R.m[1][1] + R.m[2][2] - 1) / 2)), a = std::acos(c); const Vec3 s{R.m[2][1] - R.m[1][2], R.m[0][2] - R.m[2][0], R.m[1][0] - R.m[0][1]};
  if (a < 1e-9) return s * 0.5;
  if (kPi - a > 1e-5) return s * (a / (2 * std::sin(a)));
  int k = 0; for (int i = 1; i < 3; ++i) if (R.m[i][i] > R.m[k][k]) k = i;
  double v[3]; const double d = std::sqrt(std::fmax(0, (R.m[k][k] + 1) / 2)); for (int i = 0; i < 3; ++i) v[i] = i == k ? d : (R.m[i][k] + R.m[k][i]) / (4 * d); return Vec3{v[0], v[1], v[2]} * a; }
struct Pose { Mat3 R; Vec3 p; };
using Joints = std::array<double, 6>;
}  // namespace kr12
