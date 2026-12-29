# SpanLab

在 MoonBit 中计算平面梁、刚架和桁架的静力与振动响应。核心问题是移动荷载在什么位置、以什么速度经过结构时，会产生多大的响应。给定一套节点、材料、约束和路径，程序可以找到准静态控制位置，回放该位置的内力，再比较不同速度下的位移时程。全部求解代码使用 MoonBit，计算时不调用 Python、原生库或网络服务。

**SpanLab 0.1.1**　[GitHub](https://github.com/Derk2006new/SpanLab) · [Mooncakes](https://mooncakes.io/docs/Derk2006new/spanlab@0.1.1) · [CI](https://github.com/Derk2006new/SpanLab/actions/workflows/ci.yml) · MIT

支持 Wasm、Wasm GC、JavaScript。在已有 MoonBit 工程中运行 `moon add Derk2006new/spanlab@0.1.1`，然后按需在调用包的 `moon.pkg` 中导入子包。

```moonbit
import {
  "Derk2006new/spanlab/frame" @frame,
  "Derk2006new/spanlab/study" @study,
}
```

在 [cmd/demo](cmd/demo/main.mbt) 查看完整调用。该示例比较等总力的集中轮载和分布接触区，再用独立的静力计算回放峰值。

## 一分钟复现

需要 [MoonBit 工具链](https://www.moonbitlang.com/download/)。命令在项目根目录运行。

```sh
moon run cmd/demo
moon test --target wasm-gc --deny-warn
```

同一根 8 m 简支梁承受 6 kN 集中力时，跨中最大弯矩为 12 000 N·m。将相同的总力分布在 2 m 长度上，前缘行至 5 m 时弯矩达到 10 500 N·m。示例将接触区重新转换为杆件线荷载，独立做一次静力回放。

使用 Node.js 运行文件，或用 Python 标准库构建离线单页。

```sh
moon build api --target js --release --deny-warn
node tools/run.mjs examples/bridge.json
node tools/run.mjs examples/speeds.json
python tools/build_lab.py
```

双击生成的 `web/SpanLab.html`。可拖动行程、切换内力图、改变速度、导入任务和导出 JSON、SVG。选择 Gmsh 算例还能下载带结果的 MSH。页面内置的 JavaScript 模块由同一 MoonBit 源码编译。页面用于本地可信的小型模型，大任务请使用命令行。

## 推荐复核的三个问题

| 问题 | 实际输入与操作 | 可以核对的结果 |
|---|---|---|
| 等距采样漏掉了多少弯矩 | [6 m + 10 m 连续梁](examples/bridge.json)，切换到剪力再查看最大值 | 距左端 7.875 m 的截面在前轴行程 8.125 m 处达到 8.374948 kN·m。间隔 0.25 m 只能读到 7.873516 kN·m。剪力需区分到达前、此刻、经过后 |
| 提高车速对挠度有多大影响 | [20 m 简支梁](examples/crossing.json)，将速度系数从 0.5 调到 1，再查看[速度扫描](examples/speeds.json) | 10 kN 集中力从 20 m/s 提到 40 m/s，跨中动力放大系数从约 1.241 变为 1.663。扫描范围内峰值并不随速度单调增加 |
| 四个观测能否分辨两处未知力 | [荷载反演](examples/identify.json)，根据合成反力、力矩、位移与转角求两个基荷载系数，放大噪声再观察标准误 | 加权 QR 给出接近 3 与 2 的系数及未布点位置的预测。把两列基荷载改为相同后，程序拒绝给出不可辨识的估计 |

这些算例用来验证算法。传感器输入是合成数据，速度扫描只比较给定速度。文中不主张已经现场实测或可以据此作工程安全决策。

## 库结构

| 包 | 职责 |
|---|---|
| [algebra](algebra/pkg.generated.mbti) | 对角缩放、变带宽 Cholesky、广义对称特征分解 |
| [frame](frame/README.md) | 等效节点荷载、铰端凝聚与恢复、支座位移、初应变、分段截面场及能量平衡 |
| [study](study/README.md) | 工况组合、影响线、轴组和有限接触区的峰值与回放 |
| [dynamics](dynamics/README.md) | 一致质量、独立铰转角、零质量坐标处理、模态、谐响应、Newmark 时程和反应谱 |
| [crossing](crossing/README.md) | 匀速移动力的模态积分、离桥后振动、速度扫描与收敛对照 |
| [section](section/pkg.generated.mbti) | 带孔多边形的几何性质和上下缘组合应力极值 |
| [identify](identify/pkg.generated.mbti) | 异方差加权反演、可辨识性、留一预测和协方差传播 |
| [refine](refine/pkg.generated.mbti) | 梁细分、荷载及探针映射、共同观测点的振型比较 |
| [exchange](exchange/pkg.generated.mbti) | Gmsh MSH 2.2 ASCII 线网格与结果视图 |
| [api](api/pkg.generated.mbti) | 面向离线页面及 Node 的 JSON 边界，拒绝重复键、额外字段和小数索引 |

完整调用可从 [MoonBit 示例](cmd/demo/main.mbt)、[接口说明](docs/API.md)与 [22 个 JSON 任务](examples) 开始。更多内容见[技术选择与来源](docs/DESIGN.md)、[复验方法及误差](docs/VALIDATION.md)、[参赛状态](docs/CONTEST.md)。

## 验收复跑

使用 Python 3.13、Node.js 24 和 MoonBit。建议把 Python 依赖安装到隔离环境中。Linux 下 Gmsh 还可能需要 `libglu1-mesa`。浏览器验证在 Windows 优先使用已安装的 Chrome，其余环境使用 Playwright Chromium。

```sh
python -m pip install -r requirements-dev.txt
python -m playwright install chromium
python tools/verify.py --browser
```

当前本地复验和 CI 使用固定工具链 `moonc v1.0.0-rc3+59b6157b9`；运行 `moon version --all` 确认版本。验证脚本同时运行各支持后端的 debug 和 release 测试。

该命令执行三后端检查、编译及测试，对公开接口、外部数值基准、离线页面与实际模块压缩包进行验证。结果写入 `_build/validation`。验收脚本不登录、不推送、不发布。独立消费测试要求项目父目录可创建临时目录。

## 适用边界

模型限于二维、小位移、线弹性、等截面 Euler–Bernoulli 梁和轴向桁架。忽略剪切变形、几何非线性、塑性和失稳。移动力假定速度和载荷已知，无车辆悬挂、轨道不平顺或接触分离。动态峰值和反应谱需检查模态数与时间分辨率。程序适用于教学、软件交叉验证及参数研究。

[MIT 许可证](LICENSE)适用于本项目原创部分。离线页附 MoonBit 核心库的[许可](licenses/MoonBit-core-LICENSE)和[声明](licenses/MoonBit-core-NOTICE)。外部求解器只用于本地验证。详见[参考来源和 AI 辅助说明](docs/DESIGN.md)。
