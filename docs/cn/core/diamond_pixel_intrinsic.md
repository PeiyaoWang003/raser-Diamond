# Diamond-Pixel 非辐照单晶 CVD 缺陷试算

Diamond-Pixel-Intrinsic.json 复用 3x3、4500 x 4500 x 500 um 网格，
选择 DiamondIntrinsic，使用固定生长缺陷浓度，注量设为 0。

## 模型依据与适用范围

- 单晶 CVD 的替位氮施主与 NVH 受主电荷转移研究：
  https://arxiv.org/abs/0909.1190
  报道 N 施主约 Ec-1.7 eV，NVH 受主深度约 Ev+0.6--1.2 eV。
- CVD 金刚石像素的非均匀俘获和极化模型：
  https://arxiv.org/abs/physics/0409120
  该文研究多晶 CVD，支持像素中考虑体俘获与极化的方法，
  样品参数需与单晶 CVD 分开校准。
- 辐照模型对照：https://arxiv.org/abs/1705.09324
  文中有效中心及密度拟合适用于其辐照实验条件。

示例采用 N 施主 Ec-1.7 eV、NVH 受主 Ev+0.9 eV，简并因子取 1。
0.9 eV 是所报道区间内的代表值。每类 1e11 cm^-3 的浓度、
1e-15 cm^2 的电子/空穴俘获截面是低浓度敏感性试算起点。
IV/TCT/CCE 测量用于确定实际目标浓度与截面。

## 电荷、俘获与求解

施主空态带正电、电子占据后中性；受主空态中性、占据后带负电。
电子俘获率为 c_n N_t (1-f)，空穴俘获率为 c_p N_t f。
SRH 净复合项在热平衡 n*p=n_i^2 时为零。
Poisson 使用相应带电态浓度；DD 连续性方程使用净复合项。

初始载流子与本征欧姆接触取该材料的 n_i。
求解从零陷阱浓度开始，将全部固定浓度逐渐加载到目标值；
IntrinsicDefectScale=1 表示目标浓度加载完成。
失败步骤恢复先前的 Potential/Electrons/Holes，并减小加载增量。
无法达到完整目标时抛出错误。

doping.Donors/Acceptors 表示当前实现中的有效离化施主/受主密度，
通过 NetDoping=Donors-Acceptors 进入 Poisson，也参与初始和接触载流子浓度。
同一杂质电荷应按所选电离/占据模型计入一次。

DC 解对应本次接触、偏压、温度和产生率下的稳态占据。
累计照射造成的极化历史需要瞬态占据与空间电荷更新模型。
示例先使用均匀体缺陷与确定性俘获；空间随机性可在校准后增加。

## 运行

在已经启用 RASER 环境的项目根目录执行：

~~~bash
raser field Diamond-Pixel-Intrinsic -bias 0 -irr 0 -v 2>&1 | tee /tmp/pixel_intrinsic_0V.log
raser field Diamond-Pixel-Intrinsic -bias 300 -irr 0 -v 2>&1 | tee /tmp/pixel_intrinsic_300V.log
raser field Diamond-Pixel-Intrinsic -bias 300 -irr 0 -wf -v 2>&1 | tee /tmp/pixel_intrinsic_wf.log
raser signal Diamond-Pixel-Intrinsic toy/MIP_DiamondPixel_random --voltage 300 -s 10
~~~

先检查 0 V 日志中的 converged scale=1 与 Simulation finish，
再检查 300 V 对应 Potential、电子/空穴 TrappingRate 输出和九个权重势。
Signal 按新配置自动选择场目录。

diamond_intrinsic.density_scale 可依次取 1、10、100，
对应每类 1e11、1e12、1e13 cm^-3。每次改变密度后重新计算场。
也可分别改 levels 中 N 与 NVH 的密度、NVH 深度或截面。
电压步长位于该 JSON 的 field.solver.voltage_step：
初始 0.05 V，最大 0.5 V，相对误差 1e-6。
浓度加载失败对应初始稳态问题；加压阶段失败可进一步减小电压步长。

## 文件同步

服务器需要同步此示例 JSON，以及以下 Core 文件：

- physics_diamond_intrinsic.py
- physics_irradiation.py
- create_parameter.py
- initial.py
- loop_section.py

Core 文件位于 src/raser/core/field/；示例 JSON 位于
src/raser/components/device/。同步时合并服务器已有的其他改动。
