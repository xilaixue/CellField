# 材料、数据库和几何入口

以下命令从解压根目录执行，示例路径使用正斜线。独立嵌入另一个项目时，将 python cf.py 改成部署环境的 Python 和 Skill 下 scripts/sim.py 的完整路径。所有数据操作仅在获准访问的内网目录执行。

## 材料审批

材料交换字段固定为 material、property、value、unit、conditions、source。支持 UTF-8 CSV、JSON 数组、XLSX 指定工作表或手填。数值须有限，单位与模型精确匹配。µ 与 μ 是不同字符，按模板复制。来源至少记录样品号、版本、温度和实测或文献出处。导入只写本地独立 SQLite 附加版本，pending 项不能取用，纠错需新增版本。

~~~sh
python cf.py bridge literature
python cf.py bridge import .opencode/skills/simulate-cell/assets/bridge/public.csv --db materials.db
python cf.py bridge history --db materials.db
python cf.py bridge import measured.xlsx --sheet Sheet1 --db materials.db
python cf.py bridge manual --material test-A --property porosity --value 0.42 --unit 1 --conditions "25 C, dry" --source "synthetic input for training" --db materials.db
python cf.py bridge pdf paper.pdf --pages 2 4
~~~

以下示例仅在人工审核后执行。实际 id 从 history 确认。批准某条记录不代表同一材料所有温度与压力均可用。严禁将批准人占位符原样提交。

~~~sh
python cf.py bridge review --db materials.db --ids 1 --reviewer "审核人姓名" --decision approve --human-confirmed
python cf.py bridge get --db materials.db --id 1 --unit 1
python cf.py template separator --out draft.json
python cf.py material draft.json --db materials.db --id 1 --key e2 --out draft-v2.json
~~~

PDF 只从指定页的文本层检索数值与单位候选，输出上下文与文档摘要，暂不支持扫描件 OCR。先对照原图表与温度、压力、浓度再录入。不要把 OCR 结果、图像阈值或同名材料自动当成实测值。公开材料模板采用 [Landesfeind 等表 II](https://doi.org/10.1149/2.1141607jes)，文献换算复核并未验证沉积机理。

## 从授权的材料数据服务取参

v1.2 使用通用 `materials` 子命令和 `CELLFIELD_MATERIALS_` 环境变量前缀。升级时请在仓库外重建映射，更新后端调用、样品编号字段及凭据注入。旧的专用子命令和环境变量已停用。示例只描述接口格式，不对应任何实际服务。

1. 将 assets/bridge/materials.example.json 复制到由后端维护的只读配置目录。模板是假域名。替换 endpoint、query_key、rows_path、sample_field 和六列映射。后端若返回横表，先由受控适配层转成长表。不得让对话模型自定 URL、凭据或 SQL。
2. 后端为每个会话执行原有样品及项目授权。由进程环境提供 CELLFIELD_MATERIALS_ALLOWED（主机名:端口，多项以半角逗号分隔）、CELLFIELD_MATERIALS_TOKEN（最小权限 Bearer）和可选 CELLFIELD_MATERIALS_CA（内网 CA 文件）。只发 HTTPS GET，不跟随重定向。默认无网络请求。
3. 命令为 python cf.py bridge materials --config materials.internal.json --sample SAMPLE_ID --db materials.db。样品编号必须逐字吻合，缺失、歧义或零结果时要求工程师核对文件名、临时号、平行样、单位与版本。匹配失败不猜测、不回写。接口只导入参数，不直接原样拉取海量曲线。曲线对标使用已授权的标准化导出。
4. 网页上的用户电脑路径不同于服务器路径。先用现有上传、文件服务 授权下载或受控挂载，传给作业的应是本次用户有权限访问的服务器工作副本。不要开启读取任意绝对路径的公网接口。

## 图像和 CAD

~~~sh
python cf.py bridge virtual --shape 1 180 600 --px-um 0.1 --sigma-um 0.25 --phi 0.46 --seed 10 --grid 6 20 --out synthetic
python cf.py bridge pores --shape 8 90 300 --px-um 0.2 --diameters-um 0.6 1.0 --weights 0.7 0.3 --phi 0.48 --seed 11 --grid 6 20 --out spheres
python cf.py bridge segment sem.tif --px-um 0.1 --threshold 105 --void dark --roi 0 0 600 180 --grid 6 20 --out sem
python cf.py bridge segment stack.tif --px-um 0.5 --dz-um 0.5 --threshold 128 --void bright --grid 6 6 --out ct
python cf.py bridge cad part.stl --origin-um 0 0 --shape 180 600 --px-um 0.1 --unit-um 1000 --z-um 10 --inside solid --grid 6 20 --out section
~~~

- 上述像素尺寸、阈值、孔径与方向均是演示。确认灰度、标尺、配准、层序、感兴趣区、孔相与分割阈值。SEM 请去掉标尺和标签。堆栈按 z,y,x，文件夹按名称排序，应对数字补零。grid 先 y 后 x，需能整除图像。mask.npz 的 void 表示孔相。fraction.csv 为各块平均孔隙率。preview.png 和 meta.json 供核对。层析投影不是任意方向上真实截面。
- virtual 使用周期高斯随机场。pores 为周期可重叠圆或球，权重为数目权重，不保证连通性与实测孔喉一致。STL 需单位缩放和切面 z。DXF 需缩放，限无弧无宽度闭合多段线与圆，不传 z。STEP/STP 使用可选 CadQuery，以 mm 为几何基准，指定 z 而不传 unit-um。几何入口生成截面栅格，不保留完整 CAD 约束或装配历史。
- 二维映射需在确认后另存。先运行下方第一行只读检查。第二行仅在尺度、朝向、适用性已由人确认后运行。再对已填写 width、d1、dc、d2 且 deficit=0 的研究工程生成新版本。若某块全孔或全固，回到有物理依据的代表单元复核，不能把 0/1 手工裁剪成小正数。

~~~sh
python cf.py bridge check-map synthetic --width-um 60 --thickness-um 18 --reservoir-edge top
python cf.py bridge check-map synthetic --width-um 60 --thickness-um 18 --reservoir-edge top --reviewer "审核人姓名" --human-confirmed --out reviewed
python cf.py attach-map draft.json reviewed --out mapped.json
python cf.py attach-volume voxel-study.json ct --out voxel-mapped.json
~~~

三维体素计算需与分割图尺寸和间距一致，各方向 4–50 格。z 沿导电方向，孔相使用 matrix，固相使用 inclusion，显式设 radius=0。仅在工程师确认体素方向与代表性后才连接。大图应选择经验证的小型 ROI 或建立独立网格收敛研究。导入会清除工程确认。

