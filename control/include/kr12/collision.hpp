#pragma once
#include "kinematics.hpp"
#include "trajectory.hpp"
namespace kr12 {
/// Smallest distance (m) between capsules of bodies that are not neighbours, and between the arm and the floor. Negative: contact.
/// Early exit: the search stops once a value below `stopBelow` is found.
double clearance(const Joints& q, double stopBelow = -1e9);
/// Samples a planned motion finely enough that no body point moves more than about 18 mm between samples.
bool pathClear(const Motion& m, double margin = .020);
}  // namespace kr12
