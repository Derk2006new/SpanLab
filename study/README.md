# 组合工况与准静态移动荷载

给定同一平面结构、几组固定荷载和一条有方向的梁路径，`study` 回答两个问题。哪一组荷载控制某个截面的响应？车辆行进到什么位置时，指定截面的弯矩、剪力或挠度达到极值？

## 从公开接口复验

在项目根目录运行下列命令。第三条通过命令行送入四条车辆通行记录和四组静力组合，需要安装 NumPy、SciPy。完整数值见[独立复验记录](../docs/study-results.json)。

```sh
moon test study --target wasm-gc --deny-warn
moon build api --target js --release
python tools/study_oracle.py
```

| 算例 | 独立判断的依据 | 得到的结果 |
|---|---|---|
| 8 m 简支梁，从右向左移动单位力，在距左端 2 m 处测竖向位移 | 以单位力距右端的距离 z 作自变量，位移极值满足 3z² = 8² − 2² | 前轴走过 4.472135955 m，极值落在两个事件之间 |
| 6 m + 10 m 两跨等截面连续梁，沿反向通过载荷为 10、7.5 和 6 的三根轴 | 去掉中间支承，再用该点位移为零求冗余反力。叠加简支梁格林函数即可计算截面响应 | 在距左端 7.875 m 的截面，最大弯矩约 8.37494831，前轴走过 8.125 m。若只按 0.25 m 取样，最大值约 7.87351608 |
| 两根车轴只相距 0.00037 m 的合成边界例 | 两个轴的剪力突跳位置互不相同 | 在 4.3127 m 和 4.31307 m 处分别保留事件。最大弯矩约 28.206203，剪力峰在第二处过后 |
| 两支座同向平移 0.125，固定荷载按正、负、零系数混合 | 两支座的共同位移与荷载系数无关 | 零荷载行仍有 0.125 的竖向位移。每个观测量都能查到控制组合名称 |

这些是合成算例，力和弹性模量使用同一套力、长度单位。输出弯矩的单位为力乘长度。参考侧按力的平衡、简支梁封闭解与位移兼容计算，用 SciPy 独立搜索区间内峰值，并用高斯求积核对曲线面积。轮轴与组合工况核对 1,468 个标量，分布荷载核对 496 个，另检查控制行名称和未知工况报错。

## 有限接触长度

`Influence.sweep` 可同时处理多段移动均布力。每块的 offset 表示前缘落后于第一块的行程，extent 是沿路径的接触长度，intensity 是每单位路径长度的力。多个块可以重叠。对每个块用前后缘影响值之差计算响应导数，按分段三次函数积分，得到连续的分段四次响应。退出后的净增量 closure 应接近零。用 `block_load` 可以把任一位置重新裁剪到实际杆件上。外部验证将两段接触区直接与梁的格林函数积分，避免重复被测算法。

## 在 MoonBit 应用中调用

在 `moon.pkg` 导入 `"Derk2006new/spanlab/study" @study` 和 `"Derk2006new/spanlab/frame" @frame`。下例写在可抛错函数内，`model` 的第 0 根杆是由左到右、长度大于 4 m 的梁，`base` 是基础工况。数组下标从 0 开始。

```moonbit
let path : Array[@study.Leg] = [{ bar: 0, reverse: false }]
let probes : Array[@study.Probe] = [
  { name: "M", kind: "moment", index: 0, x: 4.0, right: true },
  { name: "V", kind: "shear", index: 0, x: 4.0, right: true },
]
let axles : Array[@study.Axle] = [
  { offset: 0.0, weight: 10.0 },
  { offset: 2.5, weight: 8.0 },
]
let passage = @study.moving(model, base, path, axles, probes)
let peak = passage.tracks[0].maximum
let simultaneous = passage.sample(peak.position, side=peak.side)
```

固定工况用 `envelope(model, cases, combinations, probes)`。每个 `Case` 带唯一名称，`Combination.factors` 中的 `source` 按该名称寻址，`scale` 可为负值。组合为空时保留每个原工况。程序按系数缩放节点荷载、点力、线荷载和自由应变，并在同一已分解系统中求解。给定位移始终只施加一次。`governing(j, maximum=false)` 返回第 j 个观测量最小时整行同时发生的响应。数值完全相同的控制行保留先输入的一行。

同一模型、路线和观测点要试多辆车时，先用 `influence(model, path, probes)`。更换车辆时调用 `apply(axles, baseline=Some(values))`，其中 `values` 是 `evaluate(model, base, probes)` 的结果。省略基线只得到车轮引起的增量。`line()` 返回单个单位荷载的影响线，`integrate(a, b)` 返回该区间每条曲线的带符号面积。对单位荷载影响线，面积乘以同向均布荷载强度即可得到相应增量。

## 坐标、极限与搜索方法

- `reaction` 和 `displacement` 以 `index` 指定全局自由度，`x=0`。每个节点按水平、竖直、逆时针转角排序。截面类观测 `axial`、`shear`、`moment`、`u`、`v`、`rotation` 的 `index` 是杆号，`x` 从杆端 a 起沿局部正轴量取。车轮反向行驶时观测坐标和响应正方向保持原定义。
- 路径由首尾相接的梁组成。`reverse=true` 表示从 b 走到 a。轮重乘全局向量 `(fx, fy)`，默认向下 `(0, −1)`。第一个轴的 `offset=0`，其余轴依次给出距前轴的正距离。前轴坐标从 0 到路径长度加最后一个轴的间距，驶入或驶出时只计仍在路径内的轴。轮子恰在共用节点只施加一次节点力。
- `right` 指截面局部坐标的右侧。为 true 时，观测截面左边的自由体计入正好压在截面上的点力。峰值的 `side` 沿车辆行驶方向解释。取值 `at` 表示该位置，`before`、`after` 表示刚到之前和刚过之后的极限。跳跃处的极限可能只可无限逼近。可将所报的 `position` 和 `side` 同时传给 `sample` 查看其他量。`vehicle_load(..., cuts=probes)` 可还原指定位置的实际车轮载荷，供静力求解重放。
- 每个节点和观测截面都是单位力路径的分段点。等截面 Euler–Bernoulli 梁的一致节点力随接触位置至多为三次，线性求解与静凝聚保持次数。接触点未跨越观测截面时，恢复响应的区间特解也至多为三次。程序在每段内部的 1/8、3/8、5/8、7/8 处求响应，独立求解端点，避免把剪力跳跃拟成连续斜坡。对 m 段路径，单位力阶段共求解 5m+1 次，所有探针共享这些解。
- 按轴距平移影响线，取全部分段点的有序并集。每段用 `t = 2(x−x0)/(x1−x0)−1` 表示，再将各轮系数合并。检验导数在开区间内的实根、事件实际值和每侧极限。接触位置相差不超过 8 倍机器精度乘所在坐标时按同一事件处理；若因此有任何一根轴的相邻分段合并，会报告尺度错误。

适用范围为线性、小变形、准静态、等截面杆件。路径必须沿梁单元，桁架可以作为结构的其他部分。极值仅针对指定的观测点。车辆惯性、路面不平度、接触跳离和设计规范验算均超出该模型。实现限制为最多 256 根轴、2,048 个观测量、8,192 个单轴分段，另对观测量与事件数的乘积设有内存和运算上限。影响线与多集中荷载的理论背景见 [Udoeyo，Influence Lines for Statically Determinate Structures](https://eng.libretexts.org/Bookshelves/Civil_Engineering/Structural_Analysis_%28Udoeyo%29/01%3A_Chapters/1.09%3A_Influence_Lines_for_Statically_Determinate_Structures)。
