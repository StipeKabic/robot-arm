# KR-12/2000, a six-axis camera arm

Engineering package and master's thesis for a six-axis arm that carries a 12 kg camera head at 1998 mm reach and 3200 mm height.

This is a design release for one prototype. Nobody has built or measured the machine. Every number comes from calculation or simulation, and the machine has no declaration of conformity.

## Where to start

| You want to | Open |
|---|---|
| read the whole story | [thesis/main.pdf](thesis/main.pdf) |
| see the arm move | [sim/simulator.html](sim/simulator.html), in any browser with WebGL 2 |
| open it in CAD | [cad/KR12-2000_assembly.step](cad/KR12-2000_assembly.step), parts in `cad/step/` |
| have parts made | [manufacturing/KR12-2000_drawings.pdf](manufacturing/KR12-2000_drawings.pdf) with the STEP files |
| order components | [manufacturing/KR12-2000_BOM.xlsx](manufacturing/KR12-2000_BOM.xlsx) |
| wire the cabinet | [electrical/KR12-2000_schematics.pdf](electrical/KR12-2000_schematics.pdf) and the lists next to it |
| assemble and service it | [docs/manual.pdf](docs/manual.pdf) |
| test it | [docs/test_plan.pdf](docs/test_plan.pdf) |
| review safety | [docs/safety_file.pdf](docs/safety_file.pdf) |
| port the controller | [control/twincat/README.md](control/twincat/README.md) |

## Result against the brief

| Requirement | Brief | Design |
|---|---|---|
| Axes | 6 | 6 |
| Payload | 12 kg | 12 kg, centre of gravity 150 mm in front of the flange and 30 mm off axis |
| Reach | 1998 mm | 1998 mm |
| Height | 3200 mm | 3200 mm |
| Arm mass | 104 kg | 102.1 kg |
| Total mass | 292 kg | 257.4 kg without the control cabinet |
| Speed J1 to J6 | 28.17, 24.33, 28.17, 34.33, 38, 70 rpm | the same, at full payload |

## Folders

- `arm/` requirements, catalogue data, dynamics, drive selection, stiffness, bolts, bearings, stopping
- `cad/` parametric model in CadQuery, STEP, STL, interference check, renderer
- `fem/` finite element models, welds, mechanical stops
- `control/` C++17 controller and TwinCAT adapter with tests
- `sim/` MuJoCo model, URDF, software-in-the-loop run, browser simulator
- `validation/` joint ranges, workspace, accuracy
- `electrical/`, `manufacturing/`, `safety/` scripts and their output
- `docs/`, `thesis/` LaTeX sources and PDFs
- `tools/` export scripts, `tests/` checks, `out/` results and logs

## Run it again

Needs macOS on Apple silicon, the Xcode command line tools, a TeX distribution and Python 3.12. The sparse solver uses Apple Accelerate, so the finite element step does not run on Linux or Windows as it is.

    python3.12 -m venv .venv && .venv/bin/pip install -r requirements.txt
    sh make_all.sh

The run takes about 10 minutes. `sh control/build.sh` alone builds the controller and its tests in seconds.

## Before anyone builds it

1. Confirm the assumptions with the client: payload centre of gravity, duty cycle, joint ranges, and which parts count as arm mass.
2. Get quotations. The cost of about 73,900 EUR is my estimate and can be off by 30 %.
3. Have the suppliers confirm the marked data: exact reducer ratios, B10d and PFH values, the order codes and fuses marked in the parts list. Nabtesco and Beckhoff must also confirm the radial load that the J1 to J3 pinions put on the motor bearings (thesis section 6.6.5).
4. A machinery safety engineer must check the safety file against the full text of ISO 10218-1:2025 and Regulation (EU) 2023/1230. I worked from public summaries of both.
5. Write the TwinSAFE program and compile `control/twincat/KrModule.cpp`. That file has never been compiled.
6. Test one crush tube and one welded hub before the arm is ordered. Then run the test plan.
