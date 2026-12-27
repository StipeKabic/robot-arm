#pragma once
#include <cstdint>
namespace kr12 {
/// CiA 402 / IEC 61800-7-201 drive state machine, controller side.
enum class DriveState : uint8_t { NotReady, SwitchOnDisabled, ReadyToSwitchOn, SwitchedOn, OperationEnabled, QuickStop, FaultReaction, Fault };
constexpr DriveState decode(uint16_t s) {
  if ((s & 0x4F) == 0x00) return DriveState::NotReady; if ((s & 0x4F) == 0x40) return DriveState::SwitchOnDisabled; if ((s & 0x6F) == 0x21) return DriveState::ReadyToSwitchOn; if ((s & 0x6F) == 0x23) return DriveState::SwitchedOn;
  if ((s & 0x6F) == 0x27) return DriveState::OperationEnabled; if ((s & 0x6F) == 0x07) return DriveState::QuickStop; if ((s & 0x4F) == 0x0F) return DriveState::FaultReaction; return DriveState::Fault; }
constexpr uint16_t kShutdown = 0x06, kSwitchOn = 0x07, kEnable = 0x0F, kDisableVoltage = 0x00, kQuickStop = 0x02, kFaultReset = 0x80;
/// Next control word on the way to `enable` (or down to SwitchOnDisabled). Fault reset is edge-triggered by the caller.
constexpr uint16_t command(DriveState s, bool enable, bool resetEdge) {
  if (s == DriveState::Fault) return resetEdge ? kFaultReset : kDisableVoltage; if (!enable) return s == DriveState::OperationEnabled ? kSwitchOn : kDisableVoltage;
  switch (s) { case DriveState::SwitchOnDisabled: return kShutdown; case DriveState::ReadyToSwitchOn: return kSwitchOn; case DriveState::SwitchedOn: case DriveState::OperationEnabled: return kEnable; default: return kDisableVoltage; } }
/// Cyclic process data per axis (CSP with velocity and torque offsets). Packed as mapped in the EtherCAT PDOs.
#pragma pack(push, 1)
struct TxPdo { uint16_t statusword; int32_t position; int32_t velocity; int16_t torque; int32_t followingError; uint16_t errorCode; };   // drive -> controller
struct RxPdo { uint16_t controlword; int8_t mode; int32_t targetPosition; int32_t velocityOffset; int16_t torqueOffset; };                // controller -> drive
#pragma pack(pop)
static_assert(sizeof(TxPdo) == 18 && sizeof(RxPdo) == 13, "PDO layout");
}  // namespace kr12
