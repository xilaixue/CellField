# 校准、对照与实验设计

从解压目录运行。配置和合成数据在 .opencode/skills/simulate-cell/assets/calibration 下，以下用 CAL 指代该目录。所有输入保存到本地。输出不覆盖已有文件。

## 反演

先读 [电化学方法与数值复核](electrochemistry.md)。阻抗正向模型给出两列虚部，拟合取 `Im(Z) (Ω)`，禁止直接复制 Nyquist 负虚部。单弧训练集没有负虚部时程序停止，部分数据落在感抗侧时保留全部数据并要求复核。GITT 反演不使用整段脉冲和静置曲线。先确认短时平板近似成立，并排除电容与动力学瞬态。

~~~sh
python cf.py analyze fit eis CAL/eis.csv CAL/eis.json --holdout CAL/eis_holdout.csv --out fitted.json
python cf.py analyze compare CAL/prediction.csv CAL/reference.csv CAL/compare.json --out deviation.json
~~~

|fit 类型|CSV 必需列|反演与适用范围|
|---|---|---|
|eis|f_Hz,Zre_ohm,Zim_ohm|Rs、Rct、C。单弧电路 Rs+(Rct∥C)。输入 Im(Z)，不可把 −Im(Z) 直接作为原始虚部。示例用 20 Ω、250 Ω、40 µF 合成，拟合和留出为不同频点，仅属算法回收|
|discharge|j_A_m2,Ueq_V,U_V|欧姆面积比阻与交换电流。须独立 OCV，近似相同 SOC 多电流。放电为正。不能从单倍率唯一解耦|
|gitt|t_s,U_V|已知恒通量、局部平衡斜率和尺度下的半无限平板早期扩散估计。先截取符合物理假设的时间窗，保留原始曲线和截取依据|
|thermal|t_s,T_K|单热容阶跃，拟合热导、热容。输入固定的初始温度、环境温度和功率|
|profile|x_um,h_um|一维单峰高斯的基线、幅度、中心与宽度。描述形貌，不能直接反演枝晶物性|

每类都有相应 JSON 范本。须确认 fixed、bounds、max_holdout_rmse 和误差单位。采用有界多初值最小二乘与缩放 Jacobian 奇异值检查。局部满秩不保证全局唯一。训练与留出重复数据行会中止，真实任务要按电芯、批次或温度分开，不能只拆点。结果 candidate_only、needs_review 或 screen_passed 仅表示当前筛查，绝不自动进入材料库。

compare 用于历史 COMSOL 或独立实测曲线。输入两个严格两列 CSV 和 compare.json。两文件必须先核对坐标原点、方向、单位、时间、取样位置和工况。程序对仿真预测值做线性插值，不外推、不丢弃超域参考点，返回 RMSE、偏差、MAE 和最大绝对误差。单位文本是工程师声明，无自动量纲推断。面场比较需先转成同位置、同时间的切线、面积平均或探针，不直接读取 .mph。

## DOE 和下一点建议

~~~sh
python cf.py template separator --demo --out base.json
python cf.py analyze evaluate-design base.json CAL/separator_design.json --plan
python cf.py analyze evaluate-design base.json CAL/separator_design.json --table trials.csv --out audit.json
python cf.py analyze optimize CAL/separator_design.json trials.csv --out next.json
python cf.py analyze doe CAL/design.json --table design.csv
~~~

1. 设计表只接受连续因子，名称与模型参数完全相同。objectives 的名称含单位，按 result.json 的 metrics 精确复制。正式 study 先确认基准工程，随后把 --plan 的设计范围、目标、点数与 design_digest 交人复核。人同意后才可给求解命令加 --approval 和该摘要。任何一点未通过内置自检，整批停止排序。成功结果仍需对极值和候选加密复核。
2. LHS 分层采样。观察点 Pareto 集与等权、方向校正和标准化后的高斯过程期望改进用于提出一个新候选。先确认权衡偏好。相关输入、不现实的孔隙率与曲折度组合、材料兼容性及工艺禁区需人工排除。此处不是多目标全局最优证明。
3. 全局敏感性用 method=jansen。n 用 2 的幂，总点数 n×(2+因子数)，按原顺序产生和回填。先用 evaluate-design 计算，再运行 python cf.py analyze sensitivity SETTINGS.json outputs.csv。独立均匀输入才适用，需复核采样量加倍后的排名与异常标志。输出分位数只代表指定范围传播。
4. 所有合成案例只用于软件自检。真实数据不能混入示例，未经工程师批准不得自动提交实验或改写数据库。

