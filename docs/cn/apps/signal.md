# Signal

Signal 计算 Device 对粒子 Source 的电学响应。应用项目绑定一个 Device 组件、一个 Source 组件，以及读取传感器所用的前端电子学。

## 装置

Device 组件选择传感器状态和 Field 配置。Source 组件提供粒子定义及其在 Device Geant4 几何上的入射。前端选择确定传感器电学模型，以及连接至其电极的 AFE、PCB 或 ASIC 电路。

运行配置提供事件数、随机种子、执行模式和该次运行选定的值。解析后的装置记录在 `run.json` 中。

## 计算

对于每个事件，Signal 执行以下计算：

1. [Interaction](../core/interaction.md) 将 Source 放入 Device 的 Geant4 描述中，并由沉积能量产生载流子群。
2. [Current](../core/current.md) 在所选 Field 数据中输运载流子，为每个电极产生感应电流源。
3. [Frontend](../core/frontend.md) 将这些电流源连接到传感器及所选电子学网表，计算读出波形。

Signal 保存每个事件的相互作用数据、电极电流和前端波形。[电荷收集](cce.md)和[时间分辨](timeres.md)等应用可结合自身装置与分析定义使用这套计算。

Source 可以增加 `par_num` 来表示同一个 Geant4 event 内发射的初级粒子数；省略时默认为 1。例如：

```json
"par_num": 3
```

ROOT 文件中的 `particle_edep` 树按 `track_id` 保存每条轨迹的步数、总沉积能量和电子–空穴对数，`edep_steps` 树保存对应的逐步位置与沉积。事件总沉积仍保存在 `e_dep` 中，可用下面的脚本导出 CSV 并检查粒子贡献闭合关系：

```bash
raser edep \
  --root work/MIM-Diamond/signal \
  --out work/MIM-Diamond/edep_analysis
```

其中 `particle_summary.csv` 是逐轨迹统计，`particle_event_summary.csv` 将同一 event 的各轨迹相加并与 `e_dep` 比较；`closure_error_MeV` 应接近零。

直接运行单次 `signal` 时，同样的两份统计会写入该次运行目录的
`particle_edep.csv` 和 `particle_event_edep.csv`。

