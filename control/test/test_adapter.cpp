// Tests of the fieldbus adapter: command handshake, planning in a second thread, stop while planning, bad input.
#include "adapter.hpp"
#include <cstdio>
#include <limits>
#include <thread>
using namespace kr12; static int nOk = 0, nBad = 0; static void check(bool c, const char* w) { if (c) ++nOk; else { ++nBad; std::printf("FAIL %s\n", w); } }
struct Rig { Adapter a; ImageIn in{}; ImageOut out{}; Command cmd{}; Status st{}; uint16_t sw[6]; int rel = 0;
  explicit Rig(const Joints& q) { for (int j = 0; j < 6; ++j) { sw[j] = 0x40; in.drive[j].statusword = 0x40; in.drive[j].position = int32_t(std::lround(q[j] * param::kRatio[j] * Controller::kCounts)); } }
  void cycle() { a.cycle(in, cmd, out, st); for (int j = 0; j < 6; ++j) { const uint16_t cw = out.drive[j].controlword & 0x8F; if (sw[j] == 0x40 && (cw & 7) == 6) sw[j] = 0x21; else if (sw[j] == 0x21 && (cw & 0xF) == 7) sw[j] = 0x23; else if (sw[j] == 0x23 && cw == 0xF) sw[j] = 0x27; else if (!(cw & 2)) sw[j] = 0x40; else if (sw[j] == 0x27 && (cw & 0xF) == 7) sw[j] = 0x23;
      in.drive[j].statusword = sw[j]; if (sw[j] == 0x27) { in.drive[j].position = out.drive[j].targetPosition; in.drive[j].torque = out.drive[j].torqueOffset; } }
    rel = out.brakeRequest ? rel + 1 : 0; in.safety = uint8_t(rel > 60 ? 4 : 0); }
  void run(int n) { for (int i = 0; i < n; ++i) cycle(); }
  void send(CommandType t) { cmd.type = uint16_t(t); ++cmd.id; } };
int main() {
  const Joints q0{0, .5, -.7, .2, .6, 0}, q1{.6, 1.0, -1.2, -.4, .9, .5};
  { Rig r(q0); r.cmd.id = 7; r.cmd.type = uint16_t(CommandType::Enable); r.run(50); check(r.st.mode == uint16_t(Mode::Off), "an old command is not executed after the start");
    r.send(CommandType::Enable); r.run(700); check(r.st.mode == uint16_t(Mode::Ready) && r.st.id == 8 && r.st.state == uint16_t(CommandState::Done), "enable"); check(std::fabs(r.st.payloadEstimate - 12) < .1, "payload estimate is reported");
    for (int j = 0; j < 6; ++j) r.cmd.target[j] = q1[j]; r.cmd.speed = r.cmd.acceleration = 1; r.send(CommandType::Ptp); r.run(20); check(r.st.state == uint16_t(CommandState::Busy) && r.st.mode == uint16_t(Mode::Ready), "waits for the planner");
    r.a.background(); r.cycle(); check(r.st.state == uint16_t(CommandState::Done) && r.st.mode == uint16_t(Mode::Moving), "starts after planning"); r.run(4000); double e = 0; for (int j = 0; j < 6; ++j) e = std::fmax(e, std::fabs(r.st.position[j] - q1[j])); check(e < 1e-5, "arrives");
    r.cmd.target[1] = 9; r.send(CommandType::Ptp); r.cycle(); r.a.background(); r.cycle(); check(r.st.state == uint16_t(CommandState::Rejected) && r.st.error == uint16_t(PlanError::OutOfLimits), "target outside the range is rejected"); r.cmd.target[1] = q0[1];
    r.send(CommandType::Ptp); r.cycle(); r.send(CommandType::Stop); r.cycle(); r.a.background(); r.run(5); check(r.st.mode == uint16_t(Mode::Ready) && r.st.state == uint16_t(CommandState::Rejected), "stop cancels a move that is still being planned");
    r.cmd.speed = std::numeric_limits<double>::quiet_NaN(); r.send(CommandType::Ptp); r.cycle(); check(r.st.state == uint16_t(CommandState::Rejected), "NaN is rejected"); r.cmd.speed = 3; r.send(CommandType::Ptp); r.cycle(); check(r.st.state == uint16_t(CommandState::Rejected), "speed above 100 % is rejected"); r.cmd.speed = 1;
    r.cmd.mass = 5; r.cmd.com[0] = .15; r.cmd.com[1] = 0; r.cmd.com[2] = .03; r.send(CommandType::SetPayload); r.run(3); check(r.st.state == uint16_t(CommandState::Done), "payload entry"); r.cmd.mass = 13; r.send(CommandType::SetPayload); r.run(2); check(r.st.state == uint16_t(CommandState::Rejected), "13 kg is rejected"); }
  { // a drive fault between planning and start must win over the plan
    Rig r(q0); r.cycle(); r.send(CommandType::Enable); r.run(700); for (int j = 0; j < 6; ++j) r.cmd.target[j] = q1[j]; r.cmd.speed = r.cmd.acceleration = 1; r.send(CommandType::Ptp); r.cycle(); r.a.background(); r.in.safety = 1; r.a.cycle(r.in, r.cmd, r.out, r.st); r.a.cycle(r.in, r.cmd, r.out, r.st); check(r.st.mode == uint16_t(Mode::Fault), "STO wins over a finished plan"); }
  { // planner in a real second thread, also run with the thread sanitizer
    Rig r(q0); r.cycle(); r.send(CommandType::Enable); r.run(700); std::atomic<bool> end{false}; std::thread bg([&] { while (!end) { r.a.background(); std::this_thread::yield(); } }); r.cmd.speed = r.cmd.acceleration = 1; int done = 0;
    for (int k = 0; k < 6; ++k) { for (int j = 0; j < 6; ++j) r.cmd.target[j] = (k % 2 ? q0 : q1)[j]; r.send(CommandType::Ptp); for (int i = 0; i < 2000000 && !(r.st.id == r.cmd.id && r.st.state == uint16_t(CommandState::Done) && r.st.mode == uint16_t(Mode::Ready)); ++i) { r.cycle(); if (r.st.state == uint16_t(CommandState::Busy)) std::this_thread::yield(); } done += r.st.state == uint16_t(CommandState::Done); }
    end = true; bg.join(); check(done == 6, "six moves with a planner in its own thread"); }
  std::printf("adapter: %d checks passed, %d failed\n", nOk, nBad); return nBad != 0; }
