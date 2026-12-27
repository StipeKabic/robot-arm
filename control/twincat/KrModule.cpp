// TwinCAT 3 C++ module around kr12::Adapter.
// STATUS: NOT COMPILED, NOT TESTED. It needs Visual Studio with the TwinCAT 3 XAE and the driver kit, which run on Windows only.
// How to use it: create a "TwinCAT Module Class with Cyclic IO" with the wizard, name it KrModule, add the core sources and adapter.hpp to
// the project, define the data areas below in the TMC editor, and copy the bodies of this file into the generated methods. The wizard
// generates class ids, interface maps and the state machine, so they are not repeated here. adapter.hpp is the tested part.
//
// Data areas in the TMC editor
//   Inputs   (Input-Destination)   In       kr12::ImageIn    map drive[j] to the TxPDO of axis j, `safety` to the TwinSAFE standard outputs
//   Outputs  (Output-Source)       Out      kr12::ImageOut   map drive[j] to the RxPDO of axis j, `brakeRequest` to a TwinSAFE standard input
//   Command  (Input-Destination)   Cmd      kr12::Command    link to a PLC output variable
//   Status   (Output-Source)       Stat     kr12::Status     link to a PLC input variable
//   Parameters                     Offset   LINT[6]          encoder position at the zero pose, from the referencing procedure
// Tasks: "Motion" 1 ms, priority 1, calls CycleUpdate. "Planner" 10 ms, lower priority, calls the same method through a second cyclic caller.
#include "TcPch.h"
#pragma hdrstop
#include "KrModule.h"
#include "adapter.hpp"

HRESULT CKrModule::SetObjStateSO() {                                      // SafeOp to Op: hand the module to the two tasks
  HRESULT hr = S_OK;
  for (int j = 0; j < 6; ++j) m_Adapter.controller().setOffset(j, static_cast<int32_t>(m_Parameter.Offset[j]));
  hr = FAILED(hr) ? hr : AddModuleToCaller();
  return hr;
}
HRESULT CKrModule::CycleUpdate(ITcTask* ipTask, ITcUnknown* ipCaller, ULONG_PTR context) {
  if (context == 1) { m_Adapter.background(); return S_OK; }              // context 1: planner task
  m_Adapter.cycle(m_Inputs.In, m_Inputs.Cmd, m_Outputs.Out, m_Outputs.Stat);
  return S_OK;
}
