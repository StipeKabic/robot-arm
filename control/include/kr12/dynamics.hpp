#pragma once
#include "kinematics.hpp"
namespace kr12 {
struct Payload { double m{param::kPayload.m}; Vec3 c{param::kPayload.c}; double I[6]{param::kPayload.I[0], param::kPayload.I[1], param::kPayload.I[2], 0, 0, 0}; };
/// Joint torque at the reducer output (Nm), link side only. Recursive Newton-Euler in the world frame.
Joints inverseDynamics(const Joints& q, const Joints& qd, const Joints& qdd, const Payload& pl, double gravity = param::G);
/// Motor torque (Nm) including rotor inertia and reducer efficiency in the direction of power flow.
Joints motorTorque(const Joints& q, const Joints& qd, const Joints& qdd, const Payload& pl);
/// Payload mass (kg) from the motor torque of J2 and J3 at rest, least squares, centre of mass taken from `pl`.
/// Returns false where the pose does not load these joints enough, for example with the arm upright.
bool estimatePayload(const Joints& q, const Joints& motor, const Payload& pl, double& mass);
}  // namespace kr12
