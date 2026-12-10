# 压电微执行器检修读数
资料描述二维压电截面。长和高为归一化坐标，分别对应 8 毫米和 1 毫米。下表面固定且接地，上表面电位按励磁档位指定，两侧绝缘。上表面及左右侧的面力与归一化体载荷为合成数据。
每份 geometry.csv 给出两个装夹后实际测头足迹，端点坐标属于上表面。material.csv 的 lambda 和 mu 是平面应变系数，epsilon 是介电系数，e_yy 是唯一非零的压电系数。场值、载荷和材料均采用同一归一化约定。光栅位移每一归一化单位对应 4 微米，物理倾斜读数单位为微米每毫米，电极线电荷为纳库仑每毫米。上表面外法向电位移为正时记作正电荷。
forcing.csv 给出体力和电荷源在均匀横纵网格上的输入，boundary.csv 给出外侧面力。reference_field.csv 是同一工况的独立参考，供结果与误差核对。measurements.csv 保存三个励磁档位对两个足迹的实测形式合成读数，电极线电荷是同一档位的整段电极观测，在两条足迹记录中重复出现。legacy_calibration.csv 为当前标尺在不同励磁段沿用的档位定义。
在 Linux 配置 CMake 3.16 或更新版本和一个 C++17 编译器。构建 fixture_probe 后，以一份 measurements.csv 作参数可以查看两个足迹在 2 V 档位的实际读数。CTest 包含两组样本读数检查。

mesh_levels.csv 给出三档网格。candidate_parameters.csv 是维修台可用于本次复核的备件标称方案，重量及力学系数和现场载荷沿用资料同一单位。acceptance_uncertainty.csv 给定仪器在声明量纲里的绝对误差界限，不能将误差作为实际发生的偏差。readback_requests.csv 是不同装夹下的下一次读数查询，不能交换装夹标识。对于资料里相邻标定段的共有端点，两段都能覆盖时可使用两段均承认的读数；仅一段证据有效时应展示该段及其适用方向。

holdover 目录是保留工作台基准时两份独立位移与电荷溯源记录，不是装夹结果表。旧近足迹、旧远足迹与移位后的目标足迹均以归一化 x 标记，实际位置按 8 毫米换算。next_use.csv 给出两个工位的本次读数承诺，measure_options.csv 给出当班可从原基准取到的补测和需要重装的次数、耗时与误差，只允许保留基准时做一次额外测量。sweep_limits.csv 记录实机允许探索的材料和装夹区间。

guard_stage 是有工作电极和绝缘浮置护环的分区试台。electrodes.csv 记录各外边区段和已测自由电荷允许范围。保持原装夹时，工作电极按各档励磁施加，浮置护环的电位须与同一条接线状态下的自由电荷相符，两电极间的间隔为绝缘。transfer_reference.csv 是独立的经验证电荷转移和对应光栅读数对照，电压下降时读数可能依赖先前阶段。charge_late_frames.csv 记录晚到的护环观测，工作电极和护环为不同接线。handoffs.csv 记录现有夹具的下次实际读数窗口。

## 复核工具 calib_review

除种子程序 `fixture_probe` 外，项目提供可重复使用的 C++17 复核工具 `calib_review`
（源码在 `src/`，无第三方依赖，自带三网格耦合压电有限元与带状直接求解器）。完整
用法、子命令、JSON/台账输出、实测数值验收结果（细网格场误差 ≤2%、积分偏差 ≤1%、
收敛阶 ≥1.8）与各路径结论见 [TOOL.md](TOOL.md)。快速开始：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
ctest --test-dir build --output-on-failure
build/calib_review review --root .            # 整份检修单 -> 可用区间/答复/台账
build/calib_review verify --root .            # 三网格数值门槛（退出码即判定）
build/calib_review query --root .             # 答复 readback_requests.csv
build/calib_review query --root . \
  --installation inspection_a --footprint near --volt 0.75 --mean-um 0.45
```
