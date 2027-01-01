# 按研究问题选模型与精度

CellField 1.3 的 `assess` 在本地算无量纲数、核查适用条件、显示缺项和复算计划。前端可展开“建模前判断”，也可以直接在 OpenCode 的对话内使用。所有随附工况均为合成例子。一个工程中的供液管、外部空气和隔膜微孔应分别判断。

## 先确定会改变决定的量

1. 明确目标量、方向、位置、时间窗、单位及允许的绝对或相对误差。例如要比较平均压降、最高温度、浸润时间或峰值浓差。若只问“做得准一些”，优先索要能改变决策的最小差距、测量分辨率和工况边界。
2. `purpose` 选择 `screen` 初筛、`design` 设计比较或 `validation` 验收。`tolerance_pct` 为相对给定正尺度的百分数，5 代表 5%。目标值接近零时采用经确认的绝对误差与正尺度折算。不同量不能共用无意义的归一方式，逐个复核。
3. 若有 `decision`，填 `quantity, unit, scale, gap`。初筛建议每个方案的目标偏差不超过最小差距的四分之一，`suggested_pct = min(100, 25 × gap / scale)`。这是一条工程预算约定。3200 Pa 附近需区分 64 Pa 时建议 16 Pa，即 0.5%。两方案差距为零时暂停排序。人的确认优先。缺容差时只提示建议，若也无差距则暂用 1% 筛查，始终返回缺项。
4. 使用授权数据的温度、浓度、压力、剪切速率及其范围，注明 `source`。速度和物性未知时先查来源或询问，禁止把演示输入当实测。用 SI 单位，例如 2 mPa·s 填 0.002 Pa·s。区间写 `[min,max]`，按包络估计，非概率区间。有关联的工况应逐点代入，避免拼出不存在的材料或状态。
5. 先用满足物理前提的最简候选做代表点和极端点。检查目标量变化、守恒、近似项和独立测量。若仅离散误差超标，先加密对应网格或时间步。若省略项改变排序、越过阈值或超过误差预算，再升级方程。模型间结果接近仍可能有共同偏差。

## 可复算入口

```bash
python cf.py assess --list
python cf.py assess --demo creeping
python cf.py assess --demo electrolyte --pressure
python cf.py assess --demo air --pressure
python cf.py assess --demo transition
python cf.py assess --demo trapped
python cf.py assess --demo coupled
python cf.py assess --demo ranking
python cf.py assess --demo refine
python cf.py assess --example air --out air-input.json
python cf.py chat --assess air-input.json
```

`--example` 导出输入，可用 `--out` 写新文件。`--demo` 仅用内置合成工况。选择工况的结果含 `indicators`、`candidates`、`cautions`、`questions`、`next_steps`、`digest`。`candidate` 返回码 0 表示候选，`needs_input` 返回 2 表示有缺项，`needs_review` 返回 3 要求复核。格式或参数错误为 `stopped`，将原因写到 stderr 并返回 2。`calculated=false` 表示只评估物理假设。`accuracy_certified` 始终为 false。

真正估算沿程压降前，把输入文件改成有来源的真实工况，先运行 `python cf.py assess pipe.json`。仅当 `pipe_estimate_available` 为 true，且人已核准该版物性、工况、容差与假设后，方可运行 `python cf.py assess pipe.json --pressure --confirmed-digest DIGEST`，用已确认的摘要替换 DIGEST。摘要用于防止版本错配，身份和授权由宿主管理。不能把选型摘要当工程审批。改动任一输入都要重查。

## 流动与相态

`flow` 的共同字段为 `geometry, fluid, target, rho_kg_m3, mu_Pa_s, speed_m_s, newtonian, steady`。介质选 `air, gas, electrolyte, liquid`，目标选 `pressure, mean_field, fluctuations, wetting_time`。输入速度大小，脉动需覆盖瞬时极值，反向流另核对方向和波形。密度、动力黏度、速度可给区间。牛顿性与稳态性填布尔值。Re = ρUL/μ 比较对流惯性和黏性。未知速度时，圆管和矩形通道可改填体积流量 `flow_m3_s`，与速度二选一。平均速度为 Q/A。圆管直接用 4ρQ/(πμD) 处理直径与速度的相关性。

|几何|长度和速度定义|决策限制|
|---|---|---|
|`round_pipe`|内径 `diameter_m` 和截面平均速度|先核对 `disturbed` 与 `fully_developed`。有弯头、扰动或入口发展时暂停一维估算|
|`duct`|封闭矩形通道用 `height_m, width_m` 算 2hw/(h+w)|参考宽高比、入口和几何专用判据|
|`external`|外流用沿流向的 `length_m` 和来流速度|考察边界层、分离、局部转捩及浮力，禁止沿用圆管门槛|
|`porous`|`pore_diameter_m`、`porosity` 和表观速度，孔内代表速度约为 U/ε|区分 `saturated` 与前沿浸润，注明孔径与速度口径|
|`interface`|`length_m` 和 `gamma_N_m`，取与界面运动对应的速度|独立检查两相物性、接触线和排气，必要时跟踪界面|

### 牛顿流体直圆管

以下是常规直圆管的保守筛查策略。入口、壁面和扰动能改变转捩。阈值 0.1 用来初筛 Re ≪ 1，不是精度保证。

|工况范围|保留的模型|何时升级或暂停|
|---|---|---|
|Re 上界 < 0.1|Stokes，忽略 ρ(u·∇)u，保留压力梯度、黏性与体力|瞬变仍需 ρ∂u/∂t。高精度任务与完整层流方程比较|
|0.1 ≤ Re 上界 < 2000|层流 Navier–Stokes，保留对流惯性|跨越蠕动筛查线时用同一含惯性方程覆盖两端|
|2000 ≤ Re 上界 < 2300|层流候选，仅供复核|检查扰动、粗糙度、发展长度及敏感性|
|区间触及 2300–4000，含端点|分段建模，比较转捩、层流及湍流候选|拒绝用单一平均 Re 或单一摩阻式覆盖全段|
|Re 下界 > 4000|平均沿程压降先试摩阻式，平均场可评估 RANS，波动统计再考虑尺度解析方案|复核入口湍流、闭合、壁面分辨率及采样时长。统计量可预测，瞬时轨迹不能由平均场还原|

气体另需 `sound_m_s, mean_free_path_m, density_change_pct`，分别给保守声速下界、平均自由程上界和最大相对密度变化百分数。Ma ≥ 0.3、密度变化达到 5% 与目标容差中较小者、Kn ≥ 0.01 均触发复核。Kn ≥ 0.1 时停止常规连续介质方案。低 Ma 也要检查温差与压降。脉动圆管可填 `frequency_Hz`，计算 Wo = (D/2)√(2πfρ/μ)。非牛顿流体需要流变曲线及匹配的广义 Re。零强迫流速不能排除自然对流或毛细驱动。

**可执行的平均压降**　仅限符合条件、定物性、稳态、单一标量工况的充分发展直圆管。补 `length_m`，湍流时必须给出等效砂粒粗糙度 `roughness_m`，光滑管显式填 0。采用 Darcy 摩阻因子，Δp = f (L/D) ρU²/2。层流 f = 64/Re，充分发展时与 Hagen–Poiseuille 一致。湍流解 x + 2 log₁₀(εᵣ/(3.7D) + 2.51x/Re) = 0，其中 x = 1/√f，εᵣ 为有量纲粗糙度。二分最多 80 次，摩阻因子相对区间宽度不超过 0.01% 与用户容差十分之一中较小者。工具限 εᵣ/D ≤ 0.05、Re ≤ 10⁸。只含沿程损失，不含入口、弯头或高差。数值区间不含物性与关联式本身的误差。

**速度本身未知时**　若只有驱动压差，先分离高差和局部损失，确认边界与阻力关系。用可追溯的速度范围或试算结果重新判断 Re。每轮更新速度、温度、黏度、流态和目标量，记录变化与收支。若跨转捩、候选反复切换、求解超出预算或量纲不自洽，停止并请工程师给出约束或测量。`assess` 不自动反演未知速度，也不自动派发外部 CFD 作业。

### 多孔介质和隔膜

- 饱和渗流给 `permeability_m2` 和与表观速度配套的 `beta_1_m`。在 −∇p = μU/K + ρβ|U|U 下，二次项与线性项之比上界 R = ρβKU/μ。若 Re_pore 上界 < 1 且 100R/(1+R) 不超过 5% 与一半容差中较小者，可以先比较 Darcy。否则复核 Darcy–Forchheimer、系数标定区间以及代表体积。不能从单个 Re 推断 β。
- 非饱和液体浸润给 `gamma_N_m, angle_deg, pressure_Pa, elevation_m, vented, resistance_known`。压差定义为促进浸润为正，角度从液侧量。计算 Ca = μU孔/γ 和外压差加 4γcosθ/d。驱动非正、重力项达到最小驱动的 5% 或容差、Re_pore ≥ 0.1、Ca ≥ 0.01、排气受限、明显瞬态或缺阻力标定时，暂停管束简化。困气时需另建两相及气体背压模型。Ca 和重力阈值是偏保守的筛查约定。
- `wetting` 研究工程用 `python cf.py template wetting --out wetting.json` 生成。除原始工程参数及来源，还需补 `wetting_context` 的 `rho_kg_m3, superficial_upper_m_s, vented, resistance_known, newtonian, quasi_steady, no_lateral_exchange, elevation_m, tolerance_pct, source`。工程仍按模板的 nm、mPa·s、mN/m、kPa 等单位填写，程序自动换算 SI 并由半径起伏推孔径范围。速度上界需覆盖局部各列。`check` 与求解前会重算，工程摘要绑定所有字段。旧工程须补充并重新确认。
- 管束按 z² = r²Δp有效 t/(4μF) 推进，F 为阻力因子。程序对首个输出间隔内最快一列的平均表观速度做反查，若超过申报上界就暂停。平方根解在零时刻的速度奇异，首段平均值不能证明早期惯性可忽略。报告中交代观察时间窗、标定、动态接触角与横向交换。示例模式只检查数值实现。

## 传热、传质和反应

|输入段|判断|证据和升级条件|
|---|---|---|
|`heat`|用 `h_W_m2K, k_W_mK, volume_m3, area_m2` 算 Bi = hV/(Ak)。仅 Bi < 0.1、`uniform=true` 且 `target=average` 时考虑集中热容|热点 `hotspot`、非均匀热源、各向异性或接触热阻可能要求空间传热。小 Bi 无法保证热点误差|
|`transport`|用 `speed_m_s, length_m, diffusivity_m2_s` 算质量 Pe = UL/D。上界 ≥ 0.1 先保留对流|`species` 选 `neutral, dilute_ion, concentrated_ion`。低 Pe 不能排除电迁移。浓溶液还需活度、传递数与相应本构|
|`kinetics`|填同一面积的 `j_A_m2` 绝对值与 `j0_A_m2`，并给 `symmetric, concentration_controlled`|仅对称、界面浓度已知且未受浓差控制时，令 x = \|j\|/(2j₀)，线性活化过电势相对偏差为 100(x/asinh(x)−1)%。x=0 取极限。若不超过 1% 与半数预算中较小者，才建议尝试线性化|

同一工况可同时给多段。`coupled` 例中即使流体 Re 很小，按输运方向给定的速度、长度和扩散系数计算，质量 Pe = (10⁻⁵ × 2 × 10⁻⁵)/10⁻¹⁰ = 2，需要保留对流，且热点要求空间分辨。独立判据不能拼成未经验证的耦合场。参见[电化学教材对照表](electrochemistry.md)。已有电化学求解器不会按选型提示静默改变动力学公式。

## 用对照结果决定下一步

用 `--example refine` 查看 `evidence` 样例。给出同一 `quantity, unit, scale`，同一物理模型的 `coarse, fine`，同等离散精度下对照模型的 `alternate`，以及 `residual_ok, conservation_ok`。比较绝对差除以正尺度，两级离散变化与物理模型变化分别按一半容差初筛。若定义了 `decision`，三个字段必须完全相同。独立改变网格和步长，至少三档检查收敛趋势，必要时计算 GCI。两档差值不能充当误差上界。

`validation` 另需独立 `measured, measurement_uncertainty`。后者以目标量同单位给出，记录覆盖范围和来源。偏差绝对值加不确定度超过容差即退回。输入散差、模型共同偏差、时间离散、迭代误差和测量不确定度仍需统一评估。通过初筛后仍由人决定适用范围。禁止将数值检查作为安全、寿命或实际精度承诺。

## 资料与范围

- [Manchester, Flow in pipes and channels](https://personalpages.manchester.ac.uk/staff/david.d.apsley/lectures/hydraulics2/t2.pdf#page=2) 和 [Portland State, Pipe flow](https://web.cecs.pdx.edu/~gerry/class/ME322/notes/pdf/pipeFlowMATLABa1.pdf#page=2) 用于圆管转捩与摩阻。
- [COMSOL 微流动方程](https://doc.comsol.com/6.2/doc/com.comsol.help.mfl/MicrofluidicsModuleUsersGuide.pdf#page=39)、[稀薄气体](https://doc.comsol.com/6.3/doc/com.comsol.help.mfl/mfl_ug_modeling.05.18.html)、[密度变化](https://ws-bos.comsol.com/blogs/compressibility-options-and-buoyancy-forces-for-flow-simulations/)及[脉动微流动](https://sauretlab.umd.edu/publications/2020_Dincau_Small_PulsatileFlow_Microfluidics_Review.pdf#page=5)用于区分惯性与连续介质假设。
- [CFD Module User’s Guide](https://doc.comsol.com/6.3/doc/com.comsol.help.cfd/CFDModuleUsersGuide.pdf#page=231) 介绍平均场和湍流建模。[多孔阻力关系](https://doc.comsol.com/6.4/doc/com.comsol.help.porous/porous_ug_modeling.05.04.html)、[毛细数](https://doc.comsol.com/6.4/doc/com.comsol.help.mfl/mfl_ug_modeling.05.05.html)及[封闭微通道困气研究](https://www.sciencedirect.com/science/article/pii/S0017931005004849)用于多孔和界面筛查。
- [传热量纲](https://web.eng.fiu.edu/LEVY/images/Stanford-ME%20Courses/Summary%20notes%20Heat%20Transfer.pdf#page=2)、[质量输运](https://doc.comsol.com/5.3a/doc/com.comsol.help.mfl/MicrofluidicsModuleUsersGuide.pdf#page=32)与 [NASA 数值验证说明](https://www.grc.nasa.gov/WWW/wind/valid/tutorial/verassess.html)提供进一步复核路径。

上面的 0.1、0.01、5%、四分之一与半数预算等筛查线是软件策略，具体定义见对应段落。物理文献支持方程和适用条件，项目阈值仍需用目标量对照验证。
