# 从文件调用 SpanLab

运行 `moon build api --target js --release --deny-warn` 后，使用 `node tools/run.mjs examples/bridge.json`。也可直接向进程标准输入写一个 UTF-8 JSON 对象。CLI 成功时标准输出是结果本身，失败时标准错误包含原因且退出码非零。输入上限 16 MiB。重复键、结构体多余字段和带小数的索引会报错。

在浏览器或 Node 中自行嵌入时，`analyze` 接受并返回字符串，成功时有 `ok` 和 `result` 字段，失败时有 `ok` 和 `error`。以下代码在项目根目录下的 ES 模块中运行。

```js
import { analyze } from './_build/js/release/build/api/api.js'
import { readFileSync } from 'node:fs'
const text = readFileSync('examples/bridge.json', 'utf8')
const answer = JSON.parse(analyze(text))
if (!answer.ok) throw Error(answer.error)
console.log(answer.result.tracks[0].maximum)
```

## 模型约定

- 全部索引从 0 起算。节点 i 对应全局 `3i`、`3i+1`、`3i+2` 三个自由度，依次为右、上、逆时针。角度取 rad，频率为 Hz。数值核心要求量纲自洽，页面按 m、N、kg、s、Pa 换算展示。
- `model` 有 `nodes`、`members`、`supports`、`springs` 四个数组。杆件包括端点 `a,b`、弹性模量 `e`、面积 `area`、惯性矩 `inertia`、密度 `density`、桁架标记 `truss` 及弯矩释放标记 `release_a,release_b`。约束项是 `dof,value`，对地弹簧是 `dof,k`。每次更改几何或约束需重新准备系统。
- `load` 完整对象含 `nodal,points,lines,strains` 四个数组。空数组可以表示没有该类荷载。节点力或力矩用 `dof,value`。杆件集中力 `bar,x,px,py`、局部线载 `bar,x0,x1,qx0,qx1,qy0,qy1` 从 a 端按实际长度定位。局部 y 为局部 x 的逆时针法向。初应变取 `bar,value`。密度不会自动产生自重。
- 观测 `name,kind,index,x,right` 必须命名且组内唯一。反力和位移的 `kind` 分别是 `reaction,displacement`，对应自由度号且 x 取零。杆件观测包括 `axial,shear,moment,u,v,rotation`，对应杆号与局部距离。`right=true` 在截面恰有集中力时取其局部坐标右侧值。
- 结果 `displacements,reactions` 按全局自由度排序。每个 `ends` 行按 a 端轴向力、横力、弯矩和 b 端对应三项给出。截面轴力以拉为正，弯矩以下缘受拉为正。支座反力包括对地弹簧作用。平衡残差各分量量纲不同。
- 一般任务限制 2 到 512 节点、1 到 4,096 根杆件。动力问题另限有质量与无质量坐标各不超过 384。超出资源限制需缩小问题，不能据报错推断结构失稳。

## 22 个完整输入

下表中的文件可直接交给命令行或离线页。

| 操作 | 输入样本 | 读结果时关注 |
|---|---|---|
| static | [悬臂](../examples/cantilever.json) | 端部竖向位移约 −1.06667 mm |
| diagram | [刚架](../examples/portal.json)、[三杆桁架](../examples/opensees.json) | 等距绘图点、内力候选点 critical、分量位移候选点 motion、功平衡 energy |
| envelope | [组合](../examples/combinations.json) | 用控制行号查同一荷载组合下的其余响应 |
| moving / vehicle | [轮轴全程](../examples/bridge.json)、[指定位置](../examples/vehicle.json) | piece 系数、跳跃侧、实际车轮荷载与同步观测值 |
| sweep / block | [有限接触区](../examples/sweep.json)、[区间回放](../examples/block.json) | 分布荷载的响应导数、积分漂移与杆件线载 |
| modes | [振型](../examples/modes.json) | 频率、质量归一形状、有效质量和方程残差 |
| history | [时程](../examples/history.json) | 基底加速度、相对位移、绝对加速度与离散功平衡 |
| harmonic | [谐响应](../examples/harmonic.json) | 复振幅、相位和频率 |
| spectrum | [反应谱](../examples/spectrum.json) | 单自由度振子的峰值和到达时刻 |
| crossing | [动态过桥](../examples/crossing.json) | 变步长输出时间、准静态参考、位移、速度与加速度 |
| speeds | [速度扫描](../examples/speeds.json) | 每个观测点有独立的控制速度索引 governing |
| peak_check | [加密时间输出](../examples/peak_check.json) | 样本峰值与出现时间变化 |
| crossing_convergence | [过桥收敛](../examples/crossing_convergence.json) | 分别改变网格、模态数和采样间隔，比较完整波形 |
| section / stress | [带孔截面](../examples/box.json)、[应力](../examples/stress.json) | 截面性质与同时刻的轴力、弯矩、上下缘应力 |
| refine / convergence | [梁细分](../examples/refine.json)、[频率收敛](../examples/convergence.json) | 静力一致性、分段映射、同一批原节点的振型一致度 |
| identify | [荷载反演](../examples/identify.json) | 系数、标准误、杠杆值、留一预测、未布点响应及协方差 |
| mesh | [Gmsh 线网格](../examples/mesh.json) | 原节点及单元编号、解析后模型、静力解与 result_msh 文本 |

## 边界和常见问题

**Gmsh。** 只读取 `2.2 0 8`，限定 XY 平面的一阶线与点。只给坐标设置 `length_scale`，材料和荷载需预先换成一致单位。截面按线物理组，支承按点物理组。组点力默认为总力均分，线力按单位杆长给出全局分量。接收 MSH 4.x、实体面或者二进制文件时会报错。已有结果视图需要在库调用中明确选用 `discard_results=true` 才会跳过。

**截面。** 多边形由 `outer,holes` 表示，顶点是 `x,y`。外环和孔均可反向，拒绝自交、相切、交叉和孔嵌套。限制 2,048 个顶点和 128 个孔。单轴弯曲要求使用通过形心的主轴。斜主轴截面可先用 `Shape.rotate` 对齐。应力任务先替换选定杆件的面积和惯性矩并重新求解。采用 `N/A − M(y−cy)/Ixx`，没有考虑屈曲与应力集中。

**反演。** 逐条提供传感器名、读数和严格正的标准差 `sigma`。基荷载数 1 到 64，观测数至少等于基荷载数且不超过 1,024，预测点不超过 256。标准差应与相应测量单位一致。噪声模型假设各传感器独立且标准差已知。无法删除的观测没有留一预测，零参考峰值没有放大系数。输出中的无定义值用 JSON null 表示。

**恢复路径。** 模型出错时先检查索引、约束与自由平动机构，再看单元截面、铰接与单位。不要为通过测试随意添加约束。修改同一份 MoonBit 模型或荷载的数组后，应重新求解再取截面。
