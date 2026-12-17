# 动力分析

在平面刚架上，可以先看哪些模态沿目标方向带动了较多质量，再用相同模型做窄带正弦扫频，最后用一段实际的力或基底加速度记录检查瞬态响应。若手头只有加速度记录，单自由度响应谱可以独立运行。这里采用线弹性小位移模型，适用于算法验证、比较方案及教学。

## 十秒钟验证一个周期

在仓库根目录生成命令行使用的 MoonBit JavaScript 模块。下面的演示在 1 秒内给初始静止的无阻尼振子施加恒定单位基底加速度。将 JSON 保存为 `step.json`。

```json
{
  "operation": "spectrum",
  "input": {
    "dt": 0.125,
    "acceleration": [1,1,1,1,1,1,1,1,1],
    "periods": [0,1],
    "damping": 0,
    "subdivisions": 2
  }
}
```

```sh
moon build --release --target js api
node tools/run.mjs step.json
```

周期 0 的记录直接给出地面加速度峰值 1。周期 1 秒对应圆频率 ω = 2π，解析相对位移为 (cos(ωt) − 1) / ω²。输出的 `displacement` 应约为 0.05066059，最大值首次出现在 0.5 秒，`absolute_acceleration` 约为 2。时间、长度、质量、材料和载荷要使用同一套单位。例如输入秒和 m/s² 时，位移单位为 m。

## 把静力模型用于振动计算

调用模块导入 `"Derk2006new/spanlab/frame" @frame` 和 `"Derk2006new/spanlab/dynamics" @dynamics`。以下代码可置于可抛错的函数或测试中。该模型的自由端沿 x 振动，杆的轴向刚度 EA/L 为 32，端部质量为 2，第一阶圆频率应为 4 rad/s。

```moonbit
let model : @frame.Model = {
  nodes: [{ x: 0.0, y: 0.0 }, { x: 2.0, y: 0.0 }],
  members: [{
    a: 0, b: 1, e: 32.0, area: 2.0, inertia: 0.0, density: 0.0,
    truss: true, release_a: false, release_b: false,
  }],
  supports: [{ dof: 0, value: 0.0 }, { dof: 1, value: 0.0 },
             { dof: 4, value: 0.0 }],
  springs: [],
}
let system = @dynamics.prepare(model, nodal=[0.0,0.0,0.0,2.0,0.0,0.0])
let mode = system.modes(1)[0]
let sweep = system.harmonic({
  frequencies_hz: [0.0, mode.frequency_hz, 1.0],
  alpha: 0.2, beta: 0.0,
  loads: [{ dof: 3, value: 1.6 }], probes: [3],
})
let trace = system.history({
  dt: 0.01, alpha: 0.2, beta: 0.0,
  loads: [{ dof: 3, values: [1.6,1.6,0.0,0.0] }],
  base_x: [], base_y: [], probes: [3],
})
```

扫频结果中的 `sweep[0].real[0]` 约为 0.05，对应静力位移。共振处 `sweep[1].imag[0]` 约为 −1，位移滞后正弦载荷四分之一周期。瞬态时程从静止起步，`trace.traces[0].acceleration[0]` 约为 0.8。相位采用 Re{U exp(iωt)}，`phases` 单位是弧度，幅值为零时相位字段约定为零。

调用 JSON 入口时，前三个任务共用 `model`、可选的 `nodal_mass`。模态用 `operation = "modes"` 与 `count`。扫频用 `"harmonic"`，时程用 `"history"`，把以上相应方法接受的结构体放在 `input` 字段。所有节点及自由度从零编号。完整字段见[公开接口](pkg.generated.mbti)。

## 计算约定

- 质量由材料体密度乘以截面积和杆长得到。平面梁采用轴向线性、横向三次 Hermite 位移场积分得到一致质量矩阵。桁杆两向速度均线性插值。节点附加质量为空，或按各节点 [mx, my, Jz] 连续给出，其中 Jz 是质量转动惯量。附加质量与分布质量会叠加。
- 有分布质量的梁在铰端保留独立转角。程序先移除该单元静力凝聚后的贡献，再按原始刚度及质量装配。用 `hinge_ends()` 查找内部转角对应的杆端，2i 为第 i 杆的 a 端，2i+1 为 b 端。两端铰接且平移都固定的梁仍有弯曲模态。
- 对无质量自由度 z 和有质量自由度 q 求解 Kzz·T = −Kzq，用 z = Tq 恢复静力从属位移。模态、谐响应和瞬态均可在这些坐标布置测点。外力应直接施加于有质量的自由节点坐标。约束位移只作为静态平衡基准，振动求解使用增量。
- 模态解满足 Kφ = ω²Mφ，且 φᵀMφ = 1。振型的绝对值最大分量取正，重根对应的单个向量允许在子空间内旋转。均匀基底运动使用完整质量矩阵乘以刚体平移向量，再抽出自由行，因而保留与受约束质量项的耦合。`effective_x/y` 为参与系数平方，`cumulative_x/y` 为累积有效质量。与 `total_mass()` 中对应的正总质量相除得到参与比例。
- 比例阻尼 C = αM + βK。若参考频率以 Hz 给出，可用 `fit_rayleigh` 从两组频率和阻尼比求非负的 α、β。谐响应使用全模态复分母 ωⱼ²−Ω² + iΩ(α+βωⱼ²)。无阻尼共振点会明确报错。
- 时程使用平均加速度 Newmark 法，γ = 1/2，βₙ = 1/4。载荷和基底记录均从 t=0 开始，同步非空数组必须等长。初速度和相对初位移为零，初加速度由平衡方程确定。速度、位移和 `acceleration` 相对基底，`absolute_acceleration` 在平移方向加回基底运动。能量记录以每步平均力、平均速度计算，`max_balance_error` 为动能、应变能、耗散之和与输入功之差的最大绝对值。应通过缩小步长检查相位精度。
- 单自由度谱在相邻样本间按线性加速度驱动，通过增广状态矩阵指数推进。以 `dt/subdivisions` 的离散网格取峰，仅覆盖输入时段。有阻尼时绝对加速度峰和伪加速度 ω²max|u| 通常不同。需要尾振时，应另行指定时段并按假设补零。振子周期为正时，每周期至少要有 4 个观测间隔，可继续加密直到峰值稳定。

## 范围和复验

动力包支持最多 384 个有质量坐标、384 个无质量自由坐标，节点和内部坐标合计最多 1,152 个。时程支持 2 到 200,000 个样本，同时限制矩阵运算规模及总输出量。响应谱的阻尼比取 0 到 2，细分数为 1 到 256，周期数不超过 8,192，周期数乘样本数乘细分数不超过 20,000,000。非线性、几何刚度、材料屈服、波传播和分支座不同步输入均超出本包模型范围。

```sh
moon test dynamics --target wasm-gc --deny-warn
moon build --release --target js api
python tools/dynamics_oracle.py --report docs/dynamics-results.json
```

独立对照通过公开命令行提交一座非正交门架，包含铰端、桁架斜撑、节点质量、弹簧与分布质量。用六点高斯积分直接组装 Hermite 形函数，SciPy 广义特征值、复动态刚度解、一阶状态方程梯形积分、分段线性输入的独立振子响应分别核验输出。全部结果与容差见[实跑记录](../docs/dynamics-results.json)。检验输入为可重复的合成数据。

公式及对照接口可查阅 [OpenSees 模态参与量](https://openseespydoc.readthedocs.io/en/latest/src/modalProperties.html)、[Newmark 参数约定](https://openseespydoc.readthedocs.io/en/latest/src/newmark.html)、[Rayleigh 阻尼](https://openseespydoc.readthedocs.io/en/latest/src/reyleigh.html)、[SciPy 广义特征值](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh.html)及[连续系统响应](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.lsim.html)。MoonBit 运行时只使用本项目的 `frame`、`algebra` 和标准库。
