# TwinCAT connection

`adapter.hpp` holds the command handshake and the process image. It is portable C++ and `test/test_adapter.cpp` tests it, also with the planner in a second thread under the thread sanitizer.

`KrModule.cpp` is the thin TwinCAT layer. It has not been compiled or run, because the TwinCAT tools need Windows. Before the first use:

1. Build it in TwinCAT XAE and check the size of the data areas against the two `static_assert` lines in `adapter.hpp`.
2. Check the PDO mapping of each AX8206 channel against `cia402.hpp`. The order is status word, position, velocity, torque, following error, error code, and in the other direction control word, mode, target position, velocity offset, torque offset.
3. Check the scaling. The core uses 2^20 increments per motor revolution and torque in 0.1 % of the values in `kTauCont`. Set the rated torque in the drive to the same values.
4. Run tests T01 to T05 of the test plan with one axis at a time, drives at 10 % torque limit, arm on the service bracket.

The safety program is not part of this folder. `safety/` lists the functions that have to be programmed in TwinSAFE. The daily brake test also belongs there.
