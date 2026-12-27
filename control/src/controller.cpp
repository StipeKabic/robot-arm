#include "kr12/controller.hpp"
namespace kr12 {
using namespace param;
static constexpr Joints kFollow = {.025, .025, .025, .035, .035, .05};     // rad, trips the controller fault
PlanError Controller::payloadCheck() const { double m; return plOk_ || plSkip_ || !payloadEstimate(m) || std::fabs(m - pl_.m) <= kPayTol ? PlanError::None : PlanError::PayloadMismatch; }
PlanError Controller::planPtp(const Joints& q, double v, double a, Motion& m) const {
  if (mode_ != Mode::Ready) return PlanError::OutOfLimits;
  PlanError e = payloadCheck(); if (e == PlanError::None) e = m.ptp(sp_.q, q, v, a, pl_); return e == PlanError::None && !pathClear(m) ? PlanError::Collision : e; }
PlanError Controller::planLin(const Pose& p, double v, double w, double acc, Motion& m) const {
  if (mode_ != Mode::Ready) return PlanError::OutOfLimits;
  PlanError e = payloadCheck(); if (e == PlanError::None) e = m.lin(sp_.q, p, v, w, acc, pl_); return e == PlanError::None && !pathClear(m) ? PlanError::Collision : e; }
bool Controller::start(const Motion& m) { if (mode_ != Mode::Ready || m.start() != sp_.q) return false; double x; plOk_ |= payloadEstimate(x); plan_ = m; tMove_ = 0; override_ = 1; enter(Mode::Moving); return true; }
PlanError Controller::movePtp(const Joints& q, double v, double a) { Motion m; const PlanError e = planPtp(q, v, a, m); return e == PlanError::None && !start(m) ? PlanError::OutOfLimits : e; }
PlanError Controller::moveLin(const Pose& p, double v, double w, double acc) { Motion m; const PlanError e = planLin(p, v, w, acc, m); return e == PlanError::None && !start(m) ? PlanError::OutOfLimits : e; }
void Controller::step(const Inputs& in, Outputs& out) {
  bool allEnabled = true, anyFault = false; for (int j = 0; j < 6; ++j) { q_[j] = double(in.drive[j].position - off_[j]) / kCounts / kRatio[j]; const DriveState s = decode(in.drive[j].statusword); allEnabled &= s == DriveState::OperationEnabled; anyFault |= s == DriveState::Fault || s == DriveState::FaultReaction; }
  for (int j = 0; j < 6; ++j) tauF_[j] += .02 * (in.drive[j].torque * 1e-3 * kTauCont[j] - tauF_[j]);                       // 50 ms low pass
  tm_ += kTs; const bool powered = mode_ == Mode::Ready || mode_ == Mode::Moving || mode_ == Mode::Stopping || mode_ == Mode::ReleasingBrakes;
  if (powered && in.safety.stoActive) fault(Alarm::SafetyStop); else if (powered && anyFault) fault(Alarm::DriveFault);
  if (in.safety.ss1Request && mode_ == Mode::Moving) { offAfterStop_ = true; enter(Mode::Stopping); } if (in.safety.ss1Request && mode_ == Mode::Ready) enter(Mode::ClosingBrakes);
  switch (mode_) {
    case Mode::Off: sp_.q = q_; plOk_ = false; hold(); if (request_ && !in.safety.stoActive && !in.safety.ss1Request) { request_ = false; alarm_ = Alarm::None; enter(Mode::Enabling); } break;
    case Mode::Enabling: sp_.q = q_; hold(); if (allEnabled) enter(Mode::ReleasingBrakes); else if (tm_ > 2.0) fault(Alarm::EnableTimeout); break;
    // drives already carry the gravity torque (feedforward) when the brakes open
    case Mode::ReleasingBrakes: hold(); if (in.safety.brakesReleased && tm_ > .15) enter(Mode::Ready); else if (tm_ > 1.0) fault(Alarm::EnableTimeout); break;
    case Mode::Ready: hold(); break;
    case Mode::Moving: case Mode::Stopping: {
      // a stop slows the path clock with a constant-jerk-time ramp, the arm stays on the programmed path
      if (mode_ == Mode::Stopping) { ovRate_ = std::fmax(ovRate_ - kTs / (kJerkTime * .6), -1 / .6); override_ = std::fmax(0, override_ + ovRate_ * kTs); } else ovRate_ = 0;
      tMove_ += kTs * override_; if (!plan_.eval(tMove_, sp_)) { fault(Alarm::Internal); break; } for (int j = 0; j < 6; ++j) { sp_.qdd[j] = sp_.qdd[j] * override_ * override_ + sp_.qd[j] * ovRate_; sp_.qd[j] *= override_; }
      if (tMove_ >= plan_.duration() || override_ <= 0) { hold(); const bool off = offAfterStop_ && mode_ == Mode::Stopping; offAfterStop_ = false; enter(off ? Mode::ClosingBrakes : Mode::Ready); } break; }
    case Mode::ClosingBrakes: hold(); if (tm_ > .25) enter(Mode::Off); break;
    case Mode::Fault: sp_.q = q_; hold(); if (reset_ && tm_ > .1 && !anyFault) { enter(Mode::Off); } break; }
  if (mode_ == Mode::Ready || mode_ == Mode::Moving) for (int j = 0; j < 6; ++j) { if (std::fabs(sp_.q[j] - q_[j]) > kFollow[j]) { fault(Alarm::FollowingError); break; } if (q_[j] < kQMin[j] - .01 || q_[j] > kQMax[j] + .01) { fault(Alarm::SoftLimit); break; } }
  sp_.tau = motorTorque(sp_.q, sp_.qd, sp_.qdd, pl_); const bool en = mode_ != Mode::Off && mode_ != Mode::Fault; out.brakeReleaseRequest = powered && mode_ != Mode::Fault && mode_ != Mode::ClosingBrakes;
  for (int j = 0; j < 6; ++j) { RxPdo& o = out.drive[j]; o.controlword = command(decode(in.drive[j].statusword), en, mode_ == Mode::Fault && reset_); o.mode = 8; o.targetPosition = int32_t(std::lround(sp_.q[j] * kRatio[j] * kCounts)) + off_[j];
    o.velocityOffset = int32_t(std::lround(sp_.qd[j] * kRatio[j] * kCounts)); const double pm = sp_.tau[j] / kTauCont[j] * 1000; o.torqueOffset = int16_t(std::lround(std::fmin(32000, std::fmax(-32000, en ? pm : 0)))); }
  if (mode_ != Mode::Fault) reset_ = false; }
}  // namespace kr12
