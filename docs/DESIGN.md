# 技术选择与来源

## 为什么在 MoonBit 里实现

需求场景是浏览器中的结构力学实验、离线课堂演示和上层 MoonBit 程序的批量复核。使用者需要在同一模型上改变车轴间距、速度、支座和观测点，既能看到曲线，也能取到决定峰值的实际输入。文件导入与图形导出服务于这一工作流程。

| 已有工具或资料 | 可直接利用的能力 | SpanLab 具体承担的工作 |
|---|---|---|
| [MoonStrMech 公开代码](https://assets.mooncakes.io/assets/SupremeHuaji/MoonStrMech/MoonStrMech.mbt.html) | 简支梁反力等已有闭式公式，适合快速查算单个标准问题 | 在用户指定的拓扑上装配，跨多杆路径编译影响线，同时保留反力、截面量和控制位置 |
| [anaStruct](https://anastruct-docs.readthedocs.io/en/latest/getting_started.html) | 在 Python 中建模与求解二维梁系，适合桌面计算与交叉复核 | 为不带 Python 的 MoonBit 和离线浏览器提供相同的几何与荷载输入，并在运行时复用模型 |
| [OpenSees](https://opensees.github.io/OpenSeesDocumentation/user/examples/basicExamples/basicTruss.html) | 成熟有限元生态及可查的独立桁架算例 | 聚焦小型平面线性模型，提供梁上移动力与接触区的事件定位、静力重放及动力对比 |
| [Gmsh](https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format-version-2-_0028Legacy_0029) | 前处理、物理组、网格及后处理 | 适配一阶点线网格，输入保留节点和线元 ID，写回四个节点视图与六个杆端力视图 |

上述比较只覆盖所查接口与目标使用方式，未声称是生态首个同类实现。已有成熟工具的使用者可以继续沿用现有建模流程。迁移动机限于需要 MoonBit 嵌入、单文件离线交互和程序化重放的环境。

## 关键技术决定

**一次装配，多次求解。** 一维梁单元使用轴向线性和横向三次插值。支座位移通过自由与受约束分块进入右端项。端部释放时同时凝聚刚度和荷载，再用端弯矩条件恢复独立转角。静力系统保留完整刚度供能量与反力计算，自由子矩阵作对角缩放及变带宽 Cholesky 分解。分解可复用，模型改变则需重新准备。核心没有针对超大稀疏网格优化。

**区间内求根。** 在截面、杆端和荷载边界处断开区间。力和弯矩分别用至多二次和三次多项式描述。对构件位移另行求导，递归划分单调区间，找局部、全局位移分量和转角的极值候选。合成正应力用同一位置的轴力与弯矩计算。绘图等距点只控制显示密度。

**车轮和接触区。** 移动集中力的影响线在开区间内至多三次，端点和左右极限分别保留。对一段移动均布力，积分上下限随行程同时平移。响应的导数等于前缘影响值与后缘影响值之差乘以强度，因而原响应分段至多四次。用开区间三次函数的零点与边界求峰值。固定位置重放将接触区裁剪到每根梁，再交由静力模块独立求解。

**动力响应。** 梁上有质量的铰接端保留独立旋转自由度，避免把静力释放直接套用到质量矩阵。广义特征问题通过正定质量矩阵变换为对称问题。通用输入支持 Newmark 时程，匀速车轮则利用解析的三次模态力更新状态。详见[移动力计算](../crossing/README.md)。自由振动期间还可能出现峰值，所以离桥时间和观测结束时间分开记录。

**反演与误差。** 已知工况加支座强迫位移构成基线，每个未知工况的响应列扣除无外力时的支座贡献。按传感器标准差白化，列归一后做带列主元的 Householder QR。对小于等于 1e−11 的归一主元拒绝估计。协方差来自三角方程的逆作用，留一预测用杠杆值计算。未观测处使用完整协方差传播，给出潜在响应的标准误，不含未来测量噪声。测点数量充足仍可能列相关，输出不能替代可辨识性判断。

## 资料、版本、授权与贡献

- 单元形函数可查 [TU Delft Euler–Bernoulli 梁单元](https://teachbooks.tudelft.nl/computational-modelling/structural_linear/euler_bernouilli.html)。影响线可查 [Udoeyo 的静定结构影响线章节](https://eng.libretexts.org/Bookshelves/Civil_Engineering/Structural_Analysis_%28Udoeyo%29/01%3A_Chapters/1.09%3A_Influence_Lines_for_Statically_Determinate_Structures)。Newmark 参数可查 [OpenSees Newmark 说明](https://opensees.github.io/OpenSeesDocumentation/user/manual/analysis/integrator/Newmark.html)。
- 本项目按公开数学方法独立编写。没有复制 OpenSees、anaStruct、SciPy、Gmsh、MoonStrMech 的求解器源码。OpenSees 三杆例只使用公开参数与参考数值，输入已换算为 SI。网格例由脚本调用 Gmsh 生成。其余输入为可重复的合成算例。
- Python 验证环境及外部软件独立安装，版本见 [requirements-dev.txt](../requirements-dev.txt)。它们不随源码包、模块包或演示页分发。JavaScript 演示包含由 MoonBit 核心库编译而来的代码，保留核心库的 Apache 2.0 许可与 NOTICE。
- AI 深度参与选题、设计、MoonBit 实现、示例、外部对照脚本、界面和文档。Git 使用本地 AI 辅助开发身份。参赛者需对外如实说明分工，亲自复核推导、维护代码并解释失败情形。当前记录不代表参赛者已经亲自完成这些环节，也没有虚构使用者评价。
