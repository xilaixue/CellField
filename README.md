# CellField 1.1.0

**OpenCode battery multiphysics simulation skill · 电池多物理场仿真**

[Download the full project](CellField-v1.1.0.zip) · [Offline results gallery](CellField_Examples.html) · [Git bundle](CellField.bundle)

![Current density and metal interface height](summary.png)

## Run an example

1. Download **CellField-v1.1.0.zip** and extract the complete CellField folder. Keep the hidden `.opencode` directory.
2. With 64-bit Python 3.11 or 3.12, create a virtual environment inside the extracted folder and install the pinned dependencies from your approved package index.
3. Open this folder in OpenCode or run the Python command below. See the enclosed README.md and 先读我.md for integration and verification.

~~~bash
python -m venv .venv
# Linux
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python cf.py chat --demo moving --refine
~~~

~~~powershell
# Windows
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe cf.py chat --demo moving --refine
~~~

在 OpenCode 中发送以下示例请求。

> /cell-sim 用演示参数运行移动界面与近层压缩。复核网格和时间步，展示电流密度及沉积等效厚度的分布，说明模型的适用范围。

## Included

The source archive contains the OpenCode skill, 10 specialist agent definitions, 17 CPU models, an optional PyBaMM example, data adapters, tests, and reference outputs. The downloadable HTML gallery displays 18 precomputed examples. Open the downloaded HTML in a browser.

For a Git checkout preserving all paths and executable permissions, download **CellField.bundle** and run `git clone CellField.bundle CellField`. The original project commit is `78e4b4d59930c4caf30508e6ab65c13264674a2b`.

**Verification.** The extended environment passed 40 software tests. Of 21 numerical and reference checks, 20 passed. The heat-transfer reference comparison missed the preset tolerance by 0.000753 K. The examples use illustrative or published inputs and have no company experimental validation.

**SHA-256** for CellField-v1.1.0.zip

`9ed6654c5cd395ba9950ae0799867ceb900dcfa530d7f61a1d59895b65baeb49`
