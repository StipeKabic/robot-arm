#pragma once
// Connects the control core to a fieldbus runtime. Portable C++, tested by test/test_adapter.cpp.
// cycle() runs in the 1 ms task. background() runs in a slower task of lower priority on the same or on another CPU core.
#include "kr12/controller.hpp"
#include <atomic>
namespace kr12 {
enum class CommandType : uint16_t { None, Enable, Disable, Stop, Reset, Ptp, Lin, SetPayload };
enum class CommandState : uint16_t { Idle, Busy, Done, Rejected };
/// Written by the PLC or the operator panel. A new value of `id` marks a new command, so the sender fills in the data first and the id last.
struct Command { uint32_t id; uint16_t type, reserved; double target[6]; double rotation[9]; double speed, rate, acceleration; double mass, com[3]; };   // Ptp: rad, 0..1, 0..1. Lin: m, m/s, rad/s, m/s2. Payload: kg, m from the flange
struct Status { uint32_t id; uint16_t state, error, mode, alarm; uint32_t reserved; double position[6]; double tcp[3]; double payloadEstimate; };
static_assert(sizeof(Command) == 184 && sizeof(Status) == 96, "layout shared with the PLC");
#pragma pack(push, 1)
struct ImageIn { TxPdo drive[6]; uint8_t safety; };                      // bit 0 STO active, bit 1 SS1 requested, bit 2 brakes released, echoed by TwinSAFE
struct ImageOut { RxPdo drive[6]; uint8_t brakeRequest; };
#pragma pack(pop)
class Adapter { public:
  void cycle(const ImageIn& in, const Command& cmd, ImageOut& out, Status& st) {
    Inputs i; for (int j = 0; j < 6; ++j) i.drive[j] = in.drive[j];
    i.safety.stoActive = in.safety & 1; i.safety.ss1Request = in.safety & 2; i.safety.brakesReleased = in.safety & 4;
    if (!synced_) { id_ = cmd.id; synced_ = true; }                      // never execute a command that was left over from before the start
    const CommandType t = CommandType(cmd.type); if (cmd.id != id_) {
      if (phase_.load(std::memory_order_acquire) == kIdle) { cancel_ = false; accept(cmd); }
      else if (t == CommandType::Stop || t == CommandType::Disable) { id_ = cmd.id; cancel_ = true; if (t == CommandType::Disable) c_.disable(); } }        // a stop is never kept waiting by a running plan
    if (phase_.load(std::memory_order_acquire) == kPlanned) { finish(error_ == PlanError::None && (cancel_ || !c_.start(plan_)) ? PlanError::OutOfLimits : error_); phase_.store(kIdle, std::memory_order_release); }
    Outputs o; c_.step(i, o); for (int j = 0; j < 6; ++j) out.drive[j] = o.drive[j];
    out.brakeRequest = o.brakeReleaseRequest;
    st.id = id_; st.state = uint16_t(state_); st.error = uint16_t(result_); st.mode = uint16_t(c_.mode()); st.alarm = uint16_t(c_.alarm());
    const Pose p = forward(c_.position()); for (int j = 0; j < 6; ++j) st.position[j] = c_.position()[j];
    st.tcp[0] = p.p.x; st.tcp[1] = p.p.y; st.tcp[2] = p.p.z; double m; st.payloadEstimate = c_.payloadEstimate(m) ? m : -1; }
  void background() {
    if (phase_.load(std::memory_order_acquire) != kRequested) return;
    if (CommandType(job_.type) == CommandType::Ptp) { Joints q; for (int j = 0; j < 6; ++j) q[j] = job_.target[j]; error_ = view_.planPtp(q, job_.speed, job_.acceleration, plan_); }
    else { Pose p; p.p = {job_.target[0], job_.target[1], job_.target[2]}; for (int k = 0; k < 9; ++k) p.R.m[k / 3][k % 3] = job_.rotation[k]; error_ = view_.planLin(p, job_.speed, job_.rate, job_.acceleration, plan_); }
    phase_.store(kPlanned, std::memory_order_release); }
  Controller& controller() { return c_; }
 private:
  static constexpr int kIdle = 0, kRequested = 1, kPlanned = 2;
  static bool finite(const Command& c) { double s = c.speed + c.rate + c.acceleration + c.mass + c.com[0] + c.com[1] + c.com[2]; for (double x : c.target) s += x; for (double x : c.rotation) s += x; return std::isfinite(s); }
  void finish(PlanError e) { result_ = e; state_ = e == PlanError::None ? CommandState::Done : CommandState::Rejected; }
  void accept(const Command& cmd) {
    id_ = cmd.id; job_ = cmd; state_ = CommandState::Busy; bool ok = finite(cmd);
    if (ok) switch (CommandType(cmd.type)) {
      case CommandType::Enable: ok = c_.enable(); break;
      case CommandType::Disable: c_.disable(); break;
      case CommandType::Stop: c_.stop(); break;
      case CommandType::Reset: c_.reset(); break;
      case CommandType::SetPayload: { ok = cmd.mass >= 0 && cmd.mass <= param::kPayload.m && c_.mode() != Mode::Moving; if (!ok) break; Payload p; for (double& x : p.I) x *= cmd.mass / p.m; p.m = cmd.mass; p.c = Vec3{param::A2 + param::D4 + param::D6 + cmd.com[0], cmd.com[1], param::H2 + cmd.com[2]}; c_.setPayload(p); break; }
      case CommandType::Ptp: case CommandType::Lin: ok = cmd.speed > 0 && cmd.acceleration > 0 && (CommandType(cmd.type) == CommandType::Lin ? cmd.rate > 0 : cmd.speed <= 1 && cmd.acceleration <= 1); if (ok) { view_ = c_; phase_.store(kRequested, std::memory_order_release); return; } break;
      default: ok = false; }
    finish(ok ? PlanError::None : PlanError::OutOfLimits); }
  Controller c_, view_; Motion plan_;                                    // the planner works on a copy, so the two tasks share no data that changes
  Command job_{}; std::atomic<int> phase_{kIdle}; PlanError error_{PlanError::None}, result_{PlanError::None}; CommandState state_{CommandState::Idle}; uint32_t id_{0}; bool synced_{false}, cancel_{false}; };
}  // namespace kr12
