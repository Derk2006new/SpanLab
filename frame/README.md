# 平面杆系静力计算

输入二维节点、等截面杆件、约束和荷载，输出全局位移、支反力、杆端力以及任意截面的内力与位移。模型采用小位移线弹性假设。梁采用 Euler–Bernoulli 理论，桁架杆只提供轴向刚度。适用场景包括教材算例、参数研究、独立复核和浏览器演示。工程设计还需根据用途核验材料、截面、支座假设与适用规范。

## 一根两端铰接的梁

在调用者的 `moon.pkg` 导入 `"Derk2006new/spanlab/frame" @frame`。下面的片段可放在允许抛错的函数中。取米、千牛为基准单位，弹性模量以 kN/m² 计，截面惯性矩以 m⁴ 计。模型包含一根跨度 4 m、抗弯刚度 4,000 kN·m² 的梁，承受 9 kN/m 向下的均布荷载。

```moonbit
let beam : @frame.Model = {
  nodes: [{ x: 0.0, y: 0.0 }, { x: 4.0, y: 0.0 }],
  members: [{
    a: 0, b: 1, e: 200000000.0, area: 0.01, inertia: 0.00002,
    density: 0.0, truss: false, release_a: true, release_b: true,
  }],
  supports: [{ dof: 0, value: 0.0 }, { dof: 1, value: 0.0 }, { dof: 4, value: 0.0 }],
  springs: [],
}
let load = @frame.empty_load()
load.lines.push({
  bar: 0, x0: 0.0, x1: 4.0, qx0: 0.0, qx1: 0.0, qy0: -9.0, qy1: -9.0,
})
let plan = @frame.prepare(beam)
let s = plan.solve(load)
let mid = @frame.section(beam, load, s, 0, 2.0)
let work = @frame.work_balance(beam, load, s)
println(mid.to_json().stringify())
println(work.to_json().stringify())
```

预期两端各产生 18 kN 向上反力。两个节点的全部平移为零，两端均释放了转角。跨中弯矩为 18 kN·m，挠度为 −0.0075 m，弹性应变能为 0.0864 kN·m。这个例子检验了荷载作用下的杆内变形恢复。仅插值节点平移会漏掉整段弯曲。

## 输入与符号

- 索引从零起算。节点 i 的水平、竖向、逆时针转角自由度依次为 3i、3i+1、3i+2。转角以弧度计。支座的 `value` 给出位移或转角，非零值可表示支座沉降。弹簧连接到固定地基，同一自由度上的多个弹簧并联。
- 局部 x 从 a 指向 b，局部 y 将该方向逆时针旋转 90°。坐标 x、x0 和 x1 均为从 a 端起算的实际长度。节点力采用全局坐标，点载和线载采用杆件局部坐标。线载的 q 值为单位实际杆长上的力。温度变化可以用自由轴向应变 `α ΔT` 表达。静力计算中的密度仅作为材料属性，不自动施加自重。
- `ends[i]` 依次给出两端各自的局部轴力、横向力和力矩，方向为节点作用于杆件。截面轴力拉为正，正弯矩对应下挠，正剪力满足 V = dM/dx。集中力处 `right=false` 取左极限，默认取右极限。以同一个数值给出力的作用位置和观察位置，避免舍入差使截面落在阶跃的另一侧。
- `reactions` 包含位移约束及弹簧的合计作用。位移约束和弹簧重合时，位移约束单独承担的力为该项总反力加上 k·d。铰接梁端转角见 `local_displacements`，可与节点转角不同。桁架杆的截面转角按弦线斜率报告。

## 算法与复核

1. 用局部轴向线性形函数和弯曲 Hermite 形函数计算一致荷载。线性变化的区间荷载与形函数相乘后次数最高为四，三点 Gauss 积分可精确积分该多项式。
2. 对铰接端的独立转角同时消去刚度和荷载中的相应分量。两端铰接时，弯曲对节点平移的凝聚刚度为零，荷载仍然传给节点。只移去没有接入弯曲刚度或弹簧的空闲转角。施加在空闲转角上的非零节点力矩会被拒绝。
3. `prepare` 组装包含弹簧的整体刚度，分离已知支座位移，分解自由子矩阵。重复工况使用 `plan.solve(load)`。改变几何、材料、弹簧、端部释放或支座位移后重新准备模型。公开的 `stiffness` 和 `free` 与求解所用的因子和索引互相隔离。
4. 由零端弯矩条件回代释放转角。对距截面较近一端的轴力、剪力及弯矩做分段积分，分别恢复轴移、转角及挠度。`critical_sections` 按线载边界与点载位置断段，从强度过零点及剪力二次多项式的实根提取轴力、剪力和弯矩的极值候选。返回的位移只对应这些位置，不保证包含位移极值。
5. `motion_sections` 分别对局部 u、v、转角和全局 dx、dy 求导，通过递归隔离最高四次多项式的根列出位移分量极值候选。候选集合不保证包含位移向量模长的极值。
6. `residual` 为自由节点平衡误差的最大绝对值，`balance` 依次为外力与支反力的水平合力、竖向合力、关于原点的合力矩。各项物理量的尺度和单位可能不同。比较时分别相对于代表性力和力矩归一化。

`work_balance` 对杆内 N²/(2EA)、M²/(2EI) 和线荷载作用点的力与位移乘积做四点 Gauss 积分，每段被积函数最高为六次多项式。结果按杆返回轴向与弯曲应变能；`strain_energy` 还包括弹簧。定义 W 为各项终态力与终态位移的乘积之和，包含产生指定位移所需的约束作用。计算 `defect = W − ∫ N ε₀ dx − 2U`，其中 ε₀ 为初应变，U 为总弹性应变能。相对误差的分母为各类别项绝对值之和，零荷载返回零。接近零能量的工况同时查看绝对误差。截面与能量函数应与原来求解时的输入配套使用。

## 适用范围和重跑

最多支持 512 个节点与 4,096 根杆件。整体刚度以稠密行主序存储，分解利用非零行范围。截面极值搜索与能量积分要求单根杆的点载数加两倍线载数不超过 4,096。在桁架杆上施加横向杆间荷载、模型存在机构、几何退化或材料参数异常时会返回错误。模型未包括剪切变形、剪切能、大位移、二阶效应、接触、塑性及失稳。条件过差时 `Mechanism` 指向消元中首次出现问题的自由度，精确的机构位置仍需结合连接关系复核。

```sh
moon test frame --target wasm --deny-warn
moon test frame --target wasm-gc --deny-warn
moon test frame --target js --deny-warn
```

形函数与单元方程可参照 [TU Delft 的 Euler–Bernoulli 梁单元教材](https://teachbooks.tudelft.nl/computational-modelling/structural_linear/euler_bernouilli.html)。独立工程中同类单元与释放约定可参照 [OpenSeesPy 的二维 elasticBeamColumn 文档](https://openseespydoc.readthedocs.io/en/latest/src/elasticBeamColumn.html)。本包依据数学定义用 MoonBit 实现。
