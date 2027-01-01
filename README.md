# CellField

**Battery multiphysics simulations for OpenCode · 电池多物理场仿真**

Use natural language to plan a battery study, solve a numerical model in Python, and inspect the result in an existing OpenCode conversation. CellField includes 17 CPU models, an optional PyBaMM DFN example, 10 specialist agent definitions, and tools for parameter fitting and experimental design.

[中文使用指南](先读我.md) · [电化学教材对照](.opencode/skills/simulate-cell/references/electrochemistry.md) · [模型和方程](.opencode/skills/simulate-cell/references/physics.md) · [验证记录](evidence/验收说明.md) · [API 与聊天集成](.opencode/skills/simulate-cell/references/integration.md)

![Current distribution and interface height in an illustrative metal deposition run](examples/moving-result/summary.png)

*Example only. A local deficit in separator porosity changes the current distribution. Equivalent thickness reflects a charge balance. It cannot establish deposit density or short-circuit risk.*

## Choose the physics before solving

CellField 1.3 screens assumptions against the observable and its error budget. It distinguishes pipe flow, external flow, gas effects, porous media and wetting. It also checks thermal gradients, species transport and activation kinetics. The same air stream may call for a friction law, a mean field or fluctuation statistics. An uncertain regime triggers a review.

```bash
python cf.py assess --demo air --pressure
python cf.py assess --demo trapped
python cf.py assess --demo coupled
python cf.py assess --demo ranking
```

See the [selection guide](.opencode/skills/simulate-cell/references/selection.md) and [13 reproducible inputs and outcomes](evidence/selection.json). The command can estimate straight-pipe mean friction losses. RANS, LES and two-phase CFD require separate solvers. Existing wetting studies need `wetting_context` and renewed confirmation. Prefer the versioned ZIP for installation.

## Try it

Download [the gallery](examples/CellField_Examples.html) and open the saved HTML in a browser to explore 18 precomputed examples offline. For live calculations, run these commands from the folder containing `cf.py` with 64-bit CPython 3.11 or 3.12. Use an approved Python package index.

### Windows

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
py -3.11 cf.py doctor
py -3.11 cf.py chat --demo moving --refine
```

### Linux

```bash
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python cf.py doctor
.venv/bin/python cf.py chat --demo moving --refine
```

The chat command returns JSON containing `markdown`, `metrics`, `checks`, a job directory and a list of files. The bundled [chat component](examples/cellfield-chat.js) renders a result in an existing conversation. The local viewer is optional. Run `python cf.py serve --open` to start it.

The Git checkout contains source and examples. For disconnected machines, use [prepare_wheels.py](prepare_wheels.py) on a matching staging machine with an approved package mirror, transfer the wheel folder, then run `python setup_cellfield.py --offline`. See [deployment notes](先读我.md). PyBaMM and CadQuery are optional and have separate [dependencies](requirements-optional.txt).

## Use in OpenCode

Open this directory as the project, keeping the hidden `.opencode` directory. To integrate into a different project, run `python install_opencode.py <project-folder>` to preview the files, then repeat with `--apply`. The installer stops on name conflicts. Configure the host to use the Python environment above.

Try the following in an OpenCode session with commands enabled.

> /cell-sim 用演示参数运行移动界面和近层压缩模型。对照均匀隔膜，分别检查网格和时间步，在当前对话显示电流密度、沉积厚度变异系数和适用范围。

For a study, start with explicit physical inputs, units and sources. A blank template is intentionally incomplete. The second command below returns questions with exit code 2.

```bash
python cf.py template separator --out draft.json
python cf.py chat --project draft.json
```

The [main skill](.opencode/skills/simulate-cell/SKILL.md) asks the user to review completed study inputs before solving. A digest binds approval to the input version. The host must authenticate the reviewer and enforce project access. Keep credentials, private sample data, job files and unpublished results outside the repository.

## Find a model

| Question | Model or tool | Evidence |
|---|---|---|
| Where does current concentrate across a multilayer separator? | `separator`, `moving`, `growth` | [Governing assumptions and checks](.opencode/skills/simulate-cell/references/separator.md) |
| How do pressure, wetting and elasticity affect the stack? | `pressure`, `wetting`, `solid` | [Numerical methods](.opencode/skills/simulate-cell/references/physics.md) |
| What can be extracted from a pulse, spectrum or sweep? | `gitt`, `eis`, `cv`, `discharge` | [Calibration and holdout examples](.opencode/skills/simulate-cell/references/analysis.md) |
| How do heat and species redistribute? | `thermal`, `conduction`, `crossover`, `reaction` | [Verification record](evidence/public_benchmarks.json) |
| How do geometry and discretization affect a result? | `voxel`, `poisson`, `phase` | [Geometry inputs](.opencode/skills/simulate-cell/references/bridge.md) |
| How do lithium-ion side reactions behave during a shallow cycle? | `dfn` with PyBaMM | [Example result](examples/dfn-result/report.md) |

## Electrochemical conventions

The electrochemical checks use selected sections of Allen J. Bard and Larry R. Faulkner, *Electrochemical Methods: Fundamentals and Applications*, 2nd edition, Wiley (2001). [The equation map](.opencode/skills/simulate-cell/references/electrochemistry.md) lists pages, assumptions and model-specific limits across Chapters 1, 3, 5, 6, 8, 10 and 11.

- **CV** preserves oxidation-positive current. Its example gives a raw peak magnitude ratio of 0.721 and a ratio of 1.000 after accounting for the decaying forward current. Chapter 6 uses the cathodic-positive convention. Keep the two measurements distinct.
- **EIS** exports signed Im(Z) for fitting and −Im(Z) for plotting. Chapter 10 uses the anodic-positive convention. A maximum at the edge of a frequency window is flagged.
- **GITT** reports ohmic, kinetic and diffusion contributions to voltage recovery under the stated particle model.

Run `python cf.py fundamentals` for [36 recorded checks](evidence/fundamentals.json), including eight groups of model diagnostics. These checks use synthetic inputs. The textbook itself is not distributed.

**Upgrade note** — For remote parameter imports, use `bridge materials` and the `CELLFIELD_MATERIALS_` environment variables. Rebuild the mapping outside the repository following [the adapter guide](.opencode/skills/simulate-cell/references/bridge.md). Regenerate study approvals after a version change.

## Reproduce the checks

Run the following from the project root with the virtual environment activated.

```bash
cd .opencode/skills/simulate-cell/scripts
python -m unittest discover -s tests -v
cd ../../../..
python cf.py suite --refine --formats html,csv,report --out suite-01
python cf.py fundamentals
python cf.py verify
```

The v1.3.0 validation record has 68 software tests with optional dependencies installed. The base environment skips the optional STEP test. The separate verification command returns 3 because one of 21 checks misses its predefined tolerance. The 240 × 400 finite-volume solution gives 18.254247 °C at the probe. The [published COMSOL benchmark](https://doc.comsol.com/6.4/doc/com.comsol.help.models.mph.heat_convection_2d/heat_convection_2d.html) reports 18.265 °C on a different mesh. The 0.010753 K difference exceeds the 0.010 K threshold. See [the full record](evidence/验收说明.md).

The bundled examples use illustrative or published inputs. Physical predictions require matched experimental validation. The moving-interface approximation assumes a continuous surface and small compression. It cannot predict dendrite branching, penetration, short-circuit onset, or cell lifetime.
