#pragma once
#include "params.gen.hpp"
namespace kr12 {
/// Zero-pose joint axes and points (world frame, arm stretched along +x).
inline constexpr Vec3 kAxis[6] = {{0, 0, 1}, {0, -1, 0}, {0, -1, 0}, {1, 0, 0}, {0, -1, 0}, {1, 0, 0}};
inline constexpr Vec3 kPoint[6] = {{0, 0, 0}, {0, 0, param::H2}, {param::A2, 0, param::H2}, {param::A2 + param::D4, 0, param::H2}, {param::A2 + param::D4, 0, param::H2}, {param::A2 + param::D4, 0, param::H2}};
inline constexpr Vec3 kFlange{param::A2 + param::D4 + param::D6, 0, param::H2};
struct Chain { Mat3 R[6]; Vec3 p[6]; };          // body transforms: x_world = R x_zero + p
Chain chain(const Joints& q);
Pose forward(const Joints& q);
void jacobian(const Joints& q, double J[6][6]);   // rows: v (3), w (3)
struct IkResult { int n{0}; Joints q[8]; };       // all closed-form branches that respect the joint limits
IkResult inverse(const Pose& t);
/// Branch nearest to `ref` (weighted by joint speed). Returns false when no branch is inside the limits.
bool inverseNearest(const Pose& t, const Joints& ref, Joints& out);
bool insideLimits(const Joints& q, double margin = 0);
}  // namespace kr12
