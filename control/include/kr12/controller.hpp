#pragma once
#include "collision.hpp"
#include "cia402.hpp"
namespace kr12 {
enum class Mode : uint8_t { Off, Enabling, ReleasingBrakes, Ready, Moving, Stopping, ClosingBrakes, Fault };
enum class Alarm : uint8_t { None, DriveFault, FollowingError, SoftLimit, SafetyStop, EnableTimeout, PlanFailed, Internal };
struct SafetyInputs { bool stoActive{true}, ss1Request{false}, brakesReleased{false}; };  // echo of the TwinSAFE logic, information only
struct Inputs { TxPdo drive[6]{}; SafetyInputs safety; };
struct Outputs { RxPdo drive[6]{}; bool brakeReleaseRequest{false}; };
/// Cyclic motion controller, 1 ms. step() never allocates and has a bounded run time.
/// Safety functions (STO, SBC, SS1-t, SLS, SLP) run in the TwinSAFE logic; this class only reacts to them.
class Controller { public:
  static constexpr double kTs = 1e-3, kPayTol = 3.0; static constexpr double kCounts = 1048576.0 / (2 * kPi);           // position scaling: 2^20 increments per motor revolution
  void step(const Inputs& in, Outputs& out);
  bool enable() { return request_ = mode_ == Mode::Off; } void disable() { if (mode_ == Mode::Ready) enter(Mode::ClosingBrakes); else if (mode_ == Mode::Moving) stop(true); }
  void stop(bool thenOff = false) { if (mode_ == Mode::Moving) { offAfterStop_ = thenOff; enter(Mode::Stopping); } }
  void reset() { if (mode_ == Mode::Fault) reset_ = true; }
  /// Planning takes milliseconds and belongs in a slower task. It only reads the controller. start() runs in the cyclic task and accepts a plan
  /// only if the arm is still ready and still stands where the plan begins.
  PlanError planPtp(const Joints& q, double v, double a, Motion& m) const; PlanError planLin(const Pose& p, double v, double w, double acc, Motion& m) const; bool start(const Motion& m);
  PlanError movePtp(const Joints& q, double v = 1, double a = 1); PlanError moveLin(const Pose& p, double v, double w, double acc);   // both steps at once, for tests and the simulation
  void setPayload(const Payload& p) { if (mode_ != Mode::Moving) { pl_ = p; plOk_ = false; } }
  /// Mass from the motor torque at rest, valid 0.25 s after the brakes opened. The first move is refused when it differs from the entry by more than kPayTol.
  bool payloadEstimate(double& m) const { return mode_ == Mode::Ready && tm_ > .25 && estimatePayload(q_, tauF_, pl_, m); } void skipPayloadCheck() { plSkip_ = true; }
  Mode mode() const { return mode_; } Alarm alarm() const { return alarm_; } const Joints& position() const { return q_; } const Setpoint& setpoint() const { return sp_; } void setOffset(int j, int32_t c) { off_[j] = c; }
 private: PlanError payloadCheck() const; void enter(Mode m) { mode_ = m; tm_ = 0; } void fault(Alarm a) { alarm_ = a; enter(Mode::Fault); } void hold() { sp_.qd = sp_.qdd = Joints{}; }
  Mode mode_{Mode::Off}; Alarm alarm_{Alarm::None}; double tm_{0}, tMove_{0}, override_{1}, ovRate_{0}; bool request_{false}, reset_{false}, offAfterStop_{false}; Joints q_{}; Setpoint sp_; Motion plan_; Payload pl_; bool plOk_{false}, plSkip_{false}; Joints tauF_{}; int32_t off_[6]{}; };
}  // namespace kr12
