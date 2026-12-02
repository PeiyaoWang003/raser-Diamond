# 金刚石表面像素探测器

本模型仅新增文件，复用现有 pixel、Diamond、三维 Gmsh 网格导入和多电极读出接口。参考 general_pixel.json 的阵列结构和 MIM-Diamond.json 的尺寸、材料与温度；general_pixel 原示例是硅器件，依赖外部 TCAD 场文件。

| 参数 | 初始值 |
| --- | --- |
| 金刚石尺寸 | 4500 × 4500 × 500 μm³ |
| 阵列 | 3 × 3，共九个独立电极 |
| x/y 像素间距 | 1500 μm |
| x/y 电极间隙 | 100 μm（起始假设，可调整） |
| 单电极尺寸 | 1400 × 1400 μm²，最外侧边距 50 μm |
| 像素面 | 探测器 z = 500 μm，各为 0 V |
| 背电极 | 探测器 z = 0，整面，+300 V |
| 材料 | 未掺杂 Diamond，300 K，相对介电常数 5.7 |
| 读出次序 | x 先递增，零基序号 iy * 3 + ix，中心电极为第五路 |
| 单像素电容 | 约 0.198 pF，按电极面积计算的平行板近似 |

默认背面 +300 V、像素面 0 V，空穴朝像素面漂移，平均体区电场约为 6000 V/cm。如果需要像素侧收集电子，可把此新模型的 bias.voltage 设为 -300 V。原 MIM 模型的偏置接触、俘获参数和电容均保持原样。

电极为零厚度理想接触面。间隙和侧壁未指定为接触，采用默认绝缘边界。未加入护环、金属堆叠、钝化层、封装及表面电荷。这个起始模型关闭俘获、寿命衰减和雪崩。

## 环境

在已安装 DEVSIM 的 Python 3.11 环境运行。本机本次实际验证使用 /home/peiyaowang/.venvs/raser，可通过 source /home/peiyaowang/.venvs/raser/bin/activate 激活。网格生成只依赖 Python 标准库；--plot 另外需要 matplotlib；实际场求解需要 DEVSIM 和 ROOT。以下使用命令从 /mnt/d/newraser/raser-main 运行。

## 建模与使用

生成四面体网格、几何检查记录及结构图：

    python -m raser.components.device.diamond_pixel --plot

配置检查，不执行电场计算：

    raser field Diamond-Pixel --dry-run
    raser field Diamond-Pixel -wf --dry-run
    raser signal Diamond-Pixel decay/Am241 -amp Broad_Band_Diamond --angle-deg 0 --dry-run

在依赖完整的环境中，求解实际电场和九个独立权重势：

    raser field Diamond-Pixel
    raser field Diamond-Pixel -wf

输出归属独立项目 work/Diamond-Pixel/field/<hash>/。权重势计算时目标像素为 1 V，其余像素和背电极均为 0 V；不采用单像素的周期平移近似。

本次交付的是几何模型、网格和入口检查。实际电场收敛及完整信号链需在 DEVSIM 环境中验证。定量能量沉积模拟前还应核对现有 Geant4 Diamond 分支的材料密度：它使用 G4_C，而 create_elemental 没有应用参数字典中的 3.52 g/cm³；原代码在本任务中不修改。

## 坐标与文件

Diamond-Pixel.json 中的尺寸为探测器 (x, y, z)，单位 μm。生成的 diamond_pixel.msh 采用 Gmsh 2.2 ASCII，坐标为 (探测器 z, 探测器 x, 探测器 y)，单位 cm，以匹配现有非 SDE 三维场读取器的查询顺序。此处不修改场读取逻辑。

网格包含 Diamond-Pixel 体区、九个独立像素面组、背电极面组及绝缘表面组。绝缘表面组不作为电接触导入。节点对齐每个电极边缘，独立接触没有共享节点。

diamond_pixel.summary.json 记录总体积、节点与四面体数、电极面积、接触节点独立性和边界完整性。生成器拒绝倒置四面体、非流形面、内部裂面、短接电极及不匹配的面积和体积。geometry.png 为俯视图及中央剖面示意图。

## 参数调整

修改新增的 Diamond-Pixel.json 后重新运行生成器。间隙位于 pixel_geometry，网格间距位于 mesh_generation。加密网格时修改这些配置参数，使 Field 哈希也随配置变化，再重新求解电场和权重势。默认网格用于建模起步，定量场强或电荷分享研究前必须检查网格收敛。

调整阵列时，尺寸必须等于像素数乘间距，读出列表和 Gmsh 接触列表也须同步更新。调整电极面积后，应重新计算 capacitance_pF，或提供包含寄生电容的实测值。

仅运行本模型的几何测试：

    python -m unittest discover -s tests/components -p test_diamond_pixel_mesh.py -v

DEVSIM 网格物理区域名使用 Diamond_Pixel；命令选择器和运行时区域名仍为 Diamond-Pixel。DEVSIM 的 Gmsh 文件解析器不接受物理名称中的连字符。几何修改后须重新生成网格，并重新求解场；配置哈希也会随本次名称映射修正而变化。

真实 DEVSIM 导入回归测试：

    python -m pytest tests/components/test_diamond_pixel_devsim.py -v

本次网格名称修复后，八项几何测试及一项真实 DEVSIM 导入测试通过，并已完成 raser field Diamond-Pixel -bias 0 的 0 V 求解。300 V 扫描、九个权重势及完整信号链尚未执行；不能将 0 V 验证视为它们已通过。仓库全量测试当前受 CMOS 示例导入 Gmsh 时缺少 libXft.so.2 阻断。
