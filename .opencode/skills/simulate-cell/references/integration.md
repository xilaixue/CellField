# 宿主网页与 Agent 接入

## 部署结构

建议每用户或项目一个隔离作业目录，OpenCode、受控 Python 工具和本地 API 在同一台计算节点。工作台只监听 127.0.0.1，默认端口 8765。宿主页面通过已有后端同源反代嵌入，或用 API 返回的数据自行绘图。建议后台作业队列调度多个 CPU 进程，按用户授权转发工件。未内置生产级账号、队列、集群调度、GPU 内核、单点登录或反向代理。不要把本地端口直接暴露给用户网络。

- 命令 python cf.py serve --port 8765 --out work/user-001。HTTP 同步求解，有两个并发槽，300 秒后中止，超大任务应走离线 CLI。停止服务按 Ctrl+C。CLI 使用 CELLFIELD_THREADS 控制 BLAS 线程，默认 1，独立案例优先分进程。
- 后端把站点根路径映射至内网子路径，例如 /sim/，保留末尾斜杠。重写上游 Host 为 127.0.0.1:8765。对外接入时设置随机 CELLFIELD_WEB_KEY，网关校验登录、项目权限和来源后，在发向上游的请求中设置同值 X-CellField-Key。浏览器 JS 不持有服务密钥，网关必须移除用户自带同名头。仅授权同源 iframe。上游无用户会话隔离，务必由后端维护 用户 → 作业 → 文件 权限关系，校验下载，设保留期限和资源配额。
- 默认本地工作台无共享口令。设了网关密钥时应通过网关访问。UI 首页只自动运行隔离的 separator 合成示例，不读取本地材料、材料数据服务或模型服务。模板和论文不能自动触发代码或设备指令。
- 模型本体由 Python 求解，模型结果不是大模型猜测。实际装入 OpenCode 的技能路径是 .opencode/skills/simulate-cell/SKILL.md。十个子任务在 .opencode/agents/cf-*.md。新环境用 opencode debug skill 与 opencode agent list 核查。按宿主版本及企业策略配置子任务、只读权限与可用工具。Markdown 中的只读约定不能代替宿主的权限策略。
- [OpenCode Skills](https://opencode.ai/docs/skills/) 与 [Agents](https://opencode.ai/docs/agents/)。

## 模型选型接入

将 [选型输入](selection.md) 传入 `POST /api/v1/assess` 或 `POST /api/v1/chat`。后者收到唯一字段 `assessment` 时走同一逻辑。先用 `GET /api/v1/assess/examples` 取 `air` 或 `coupled` 作为字段模板。请勿混传 `config`、审批或执行标志。HTTP 200 下仍须检查 `status` 与 `questions`。语法或字段错误返回 422。`candidate` 只表示候选方案，`needs_input` 和 `needs_review` 都要暂停本次选择。前端示例可显示无量纲数、候选、理由和后续检查。CLI 对应 `python cf.py chat --assess review.json`。两条 HTTP 接口均不执行 `--pressure`。

研究模式下 `wetting` 的 `/check` 会复核 `wetting_context`，缺项或假设不符时不能批准。有效时附加 `assessment`，交由人核对本版工程摘要。正式计算后在结果 JSON 和 Markdown 报告中保留复核信息。其他模型的选型由主 Agent 和宿主流程调度，直接调用 `/solve` 并不会自动评估所有跨物理假设。

## HTTP 契约

使用 UTF-8 的 application/json。接口不接收任意命令、数据库口令或服务器文件路径。入口前缀 /api/v1。

|方法与路径|作用|
|---|---|
|GET /models|返回 models 和 formats。每个参数定义依次为中文标签、单位、示例值、下限、上限。真实工程留空|
|GET /assess/examples|返回 13 组可编辑的合成选型输入|
|POST /assess|提交单独的 `{"assessment": 选型对象}`。返回 `cellfield.chat.v1`，`kind=assessment`，`calculated=false`，不启动求解或确认|
|POST /check|输入 {"config": 工程对象}。返回 ready 或 needs_input、questions、approval_needed、digest|
|POST /chat|输入与 /solve 相同，演示另需 explicit_demo=true。HTTP 200 的 status 区分缺参、待确认、已求解和需复核|
|POST /solve|输入 {"config": 已确认工程,"formats":["png","html","xlsx"],"refine":true}。separator 和 moving 支持 refine。返回 job、files 和 result|
|GET /files/{job}/{name}|下载该任务返回清单中的工件。HTML 默认附件下载，使用预览前检查输入数据授权|

- /solve 未确认或非法输入返回 422，忙返回 429。成功的 HTTP 响应仍需检查 result.checks 各项布尔值，禁止将状态码当成物理验收。输出保留单独的 project、result、manifest。
- 人工审核页面展示项目所有输入、来源、边界及摘要。只有用户明确点击确认才将返回的 digest 赋给原 config.approval 后提交。摘要仅用于绑定输入，后端应另记用户名与审批时间。工程数据变化后重新确认，不得由模型自行放行。
- result.fields 为二维矩阵，配套 x、y 及坐标标签。若含 xedges、yedges，应按非均匀网格绘制。frames 为时序场，volume 为 z,y,x 体场。series 与 history 独立，第一列为自变量。自研前端用 summary.png 展示静态结果，或打开 viewer.html 查看场图和曲线。
- 发行包 examples/client.py 可在本地服务启动后测试接口。远程服务接入前，先让零权限账号尝试跨项目读取并确认拒绝，避免把文件标识当作授权。

## 将结果放入现有聊天消息

前端只需提供一个现有消息容器。模型将问题转成已注册的模型名与字段，由后端校验。支持 [OpenCode 自定义命令](https://opencode.ai/docs/commands/) 的宿主可使用 .opencode/commands/cell-sim.md。没有斜杠命令的网页可以按普通自然语言请求路由到 simulate-cell。后端是否实际启用工具与子任务，需在部署环境确认。

- **CLI** 在单用户隔离的工作目录调用 `python cf.py chat --project study.json --formats png,csv,html`。无需启动 Web 服务。仅用户明确要求示范时用 `python cf.py chat --demo moving --refine`。用参数列表启动进程，禁止将自然语言拼接成 shell。解析 stdout JSON 以及退出状态。2 可能表示待输入，也可能表示执行错误，先检查 schema 和 stderr。
- **HTTP** 后端调用 POST /api/v1/chat。用 `{"config":{"mode":"study","model":"moving","params":{}}}` 可检查缺项。演示必须有完整示例参数并显式传 explicit_demo=true。返回中不带服务器路径。不要把本机路径或密钥发给浏览器。仅允许项目成员下载经授权的工件。
- **交互** 当 schema 为 cellfield.chat.v1 时，needs_input 返回 questions，needs_approval 要求展示完整参数、来源、边界和 digest。由宿主核验操作者身份、记录同意并绑定该版摘要。不可把收到 digest 当作同意。computed 表示计算完成，needs_review 表示至少一项自检需复核，两者都不代表工程认证。服务报错时展示原因，先解决问题再继续。
- **显示** 支持 Markdown 的宿主可安全渲染 markdown 和 summary.png。若使用随包的 ES 模块，以下代码在已鉴权的同源站点执行。getFileUrl 生成各项目受权限检查的下载地址，示例的 /sim/ 前缀由网关映射。必须由后端维护会话、作业和文件的授权关系。界面不会自动批准或发起计算。

~~~js
import {mountCellField} from "./cellfield-chat.js"
const getFileUrl = (job,name) => "/sim/api/v1/files/" + job + "/" + name
mountCellField(messageNode, packet, getFileUrl)
~~~

## 多 Agent 协同

优先用 OpenCode 宿主的子任务执行。项目中十个角色不指定外部模型，继承宿主配置。单独提供可选的计算后并行审查命令，供已有内网 OpenAI 兼容网关的团队使用，不是必须另建的模型服务。

~~~sh
python cf.py team run-001 --question "哪些证据还不能区分局部贫液与接触不足？"
~~~

无 --approve-payload 时只生成预览，无任何模型请求。服务管理员通过环境变量配置 CELLFIELD_LLM_URL（内网 HTTPS 地址，末尾 /chat/completions）、CELLFIELD_LLM_ALLOWED（host:port 白名单）、CELLFIELD_LLM_MODEL、CELLFIELD_LLM_TOKEN，可选 CELLFIELD_LLM_CA。禁止传到外部模型。先审查预览中的敏感信息、来源、目标与授权。若现有宿主已并行完成，无需二次传输。

确认后对同一问题使用 --approve-payload 摘要 --out opinions.json。第一组四角色，第二组五角色，最后科研评审，默认并发 5。独立验证员不接收前面角色的判断。仅发送预览显示的输入和汇总指标，不发送原始图片、三维掩膜或完整场。返回供工程师复核的意见，不会自行求解新工程、执行模型输出的命令或操作数据库。若网关不兼容，保留本机数值结果并明确说明未获得模型评审。

