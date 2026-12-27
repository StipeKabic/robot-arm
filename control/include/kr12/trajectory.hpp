#pragma once
#include "dynamics.hpp"
namespace kr12 {
/// Jerk-limited rest-to-rest law on a path parameter s in [0,1]; seven constant-jerk phases.
class SCurve { public:
  void plan(double vmax, double amax, double jmax); void stretch(double k);        // k >= 1 slows the law down uniformly
  double duration() const { return T_; } void eval(double t, double& s, double& sd, double& sdd) const;
 private: double h_[7]{}, s_[8]{}, v_[8]{}, a_[8]{}, t_[8]{}, j_{0}, T_{0}, k_{1}; void integrate(double tj, double ta, double tv); };
struct Setpoint { Joints q{}, qd{}, qdd{}, tau{}; };
enum class PlanError { None, OutOfLimits, NoSolution, BranchChange, JointSpeed, TorqueLimit, Collision, PayloadMismatch };
/// One motion segment. Planning runs in the non-real-time task, eval() in the cyclic task.
class Motion { public:
  PlanError ptp(const Joints& a, const Joints& b, double vScale, double aScale, const Payload& pl);
  PlanError lin(const Joints& a, const Pose& b, double v, double w, double acc, const Payload& pl);   // m/s, rad/s, m/s2
  double duration() const { return law_.duration(); } bool eval(double t, Setpoint& o) const; const Joints& target() const { return b_; } const Joints& start() const { return a_; }
 private: enum class Kind { Ptp, Lin } kind_{Kind::Ptp}; SCurve law_; Joints a_{}, b_{}; Pose p0_{}; Vec3 dp_, dr_; double len_{0}, ang_{0};
  bool joints(double s, const Joints& ref, Joints& q) const; PlanError limitTorque(const Payload& pl); mutable Joints seed_{}; };
}  // namespace kr12
