# calib_review — 维修台旧标定复用复核工具

`calib_review` 是随本检修单数据一起交付的可重复使用 C++17 命令行工具。它读取整份
检修单（二维压电截面、材料/候选参数、夹具载荷、上电记录、两个测头的实际足迹、分段旧
标定、网格等级、查询表，以及 `holdover/` 基准溯源与 `guard_stage/` 分区试台资料），
完成：

1. **三网格耦合压电有限元核验**：在 `mesh_levels.csv` 的三档网格（16×8 / 32×16 /
   64×32）上求解平面应变压电耦合场，与 `reference_field.csv` 独立参考逐点比较，
   并按 `geometry.csv` 的实际足迹区间（可跨过网格边）积分平均法向位移、边缘倾斜与
   整段电极线电荷。
2. **候选解释偏差表**：对 `candidate_parameters.csv` 的每个电极/材料候选（正/反极化、
   标准/偏高刚度）用同一套现场载荷正向求解，给出它与三类测量（均值位移、倾斜、线
   电荷）的逐记录偏差，并按 `acceptance_uncertainty.csv` 的仪器绝对误差界判定哪些
   解释仍一致、哪些被联合排除。电极线电荷在两条足迹记录中重复出现，代码按档位去重，
   只计一份证据。
3. **整段连续行程与足迹位置核对**：对 `legacy_calibration.csv` 的每个分段在
   `[min_volt, max_volt]` 上密采样（不是只看 0.5/1/2 V 三个档位），用已证实候选的
   连续线性模型与旧标尺的扩展不确定带比较；同时核对足迹在顶面 `[0,1]` 内、相对
   `sweep_limits.csv` 的装夹偏移允许域，并给出 ±0.15 mm 重夹偏移在段最大电压下的
   敏感度。
4. **可用标尺答复与回查台账**：`query` 对子查询给出该装夹下可沿用的旧段（含共有端点
   双段规则）或为本装夹新签发的物理模型标尺、数值带与依据；`review` 把认可区间写入
   `calib_output/approved_intervals.csv` 与 `ledger.json`，区间带装夹签名
   （geometry+material 的 FNV-1a），不得跨装夹套用。
5. **保留基准（holdover）决策**：比较 `seated/shifted` 两种解释在两个工位承诺上的
   偏差、旧足迹对目标区间的覆盖、三个补测选项的判别力/耗时/保基准属性，给出受保护
   工位与唯一一次保基准窄足迹补测建议；需重装夹的选项只进入另开检修单的结论。
6. **浮置护环（guard_stage）窗口/接线核查**：按 `charge_late_frames.csv` 的适用
   窗口、到达时刻与 `lead_id` 做证据准入；把 `transfer_reference.csv` 的正/反接线
   轨迹按 `handoffs.csv` 窗口插值，检查降档（1.6→0.55 V，t=0.8）后护环电荷携带对
   近/远足迹的影响与绑定夹具的远足迹阈值；`guard_B/new_socket` 换接线资料隔离，
   晚到帧只作其窗口内事后核对。

## 构建

需要 CMake ≥ 3.16 与一个 C++17 编译器（本环境为 clang 14；无任何第三方依赖，
自带带状 LU 直接求解器）。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

`fixture_probe` 保持原有行为（以一份 `measurements.csv` 为参数打印 2 V 档两个足迹
读数），其两个 CTest 用例不变。

## 命令

```bash
# 读取整份检修单，输出中文报告并写台账/JSON（默认 <root>/calib_output）
build/calib_review review --root /workspace [--out DIR] [--format text|json]

# 只跑三网格数值核验；全部门槛通过时退出码 0，否则 1
build/calib_review verify --root /workspace [--case inspection_a|inspection_b] [--format json]

# 批量答复 readback_requests.csv（默认即 <root>/readback_requests.csv）
build/calib_review query --root /workspace [--format text|json]
build/calib_review query --root /workspace --requests /path/to/requests.csv

# 操作员带本次装夹记录和一个新励磁读数再查询
build/calib_review query --root /workspace \
  --installation inspection_a --footprint near --volt 0.75 --mean-um 0.45
# 可选 --tilt <um/mm> --charge <nC/mm>

build/calib_review holdover --root /workspace [--format json]
build/calib_review guard    --root /workspace [--format json]
build/calib_review ledger   --csv calib_output/approved_intervals.csv
```

`--format json` 输出完整机器可读报告（`review` 同时把同一报告写入
`<out>/review_report.json`，台账写入 `ledger.json` 与 `approved_intervals.csv`）。

## 数值验收结果（随项目两份记录实测）

三网格 Q1 耦合有限元 + 五点 Lagrange 载荷表重建（对本数据的 ≤4 次平滑载荷表
恢复到机器精度）+ 无主元带状 Doolittle LU（残差 ~1e-13）：

| 记录 | 细网格场相对误差（ux 为零参考，按 uy 尺度归一） | 细网格足迹均值/线电荷偏差 | 三网格拟合收敛阶 RMSE（ux/uy/φ，阈值 1.8） |
|---|---|---|---|
| inspection_a（catalog_forward） | uy 4.96e-5，φ 2.50e-6，ux 2.18e-6 | 均值 ≤3.3e-4，电荷 1.03e-3 | 1.868 / 1.854 / 2.260 |
| inspection_b（higher_stiffness_reverse） | uy 4.42e-5，φ 2.18e-6，ux 5.94e-7 | 均值 ≤1.6e-5，电荷 1.81e-5 | 1.887 / 2.305 / 2.457 |

均满足：细网格相对场误差 ≤ 2%、非零参考足迹均值与线电荷偏差 ≤ 1%、各场收敛阶
≥ 1.8。`ctest` 中 `verify_inspection_a/b` 以进程退出码强制这些门槛。

端到端 `review`（读取整份检修单 → 输出全部可用区间与答复 + 写台账）在
`taskset -c 0,1` 下实测约 **1.3 s**、峰值 RSS 约 **31 MiB**，远低于 30 s /
512 MiB / 2 核的预算。

## 结论摘要

- **inspection_a**：`catalog_forward` 是唯一与三类测量全部一致的候选；旧段
  S1–S4 在 0–2 V 连续区间与实际足迹内全部留在原扩展不确定带内，可继续使用；
  2 V 最远足迹位移 ≈ 3.998 µm < 5 µm 顶部位移上限。查询：a/near/0.75 →
  S1 `0.43125 µm ± 0.04`；a/far/1.55 → S4 `3.100 µm ± 0.09`。
- **inspection_b**：真实配置为 `higher_stiffness_reverse`（极化反向 + μ=1.2 +
  足迹移位）；旧 S1–S4 斜率/符号不符，禁止跨装夹继承；工具按本装夹签发新标尺
  near ≈ −0.48184 µm/V、far ≈ −1.20959 µm/V（带半宽 0.035 µm）。查询：
  b/near/0.75 → −0.36138 µm；b/far/1.55 → −1.87486 µm。
- **holdover**：`held_station`（old_near@1 V）在两种解释下均与承诺
  0.352943 ± 0.055 完全一致，无需补测即可保住；`moved_station`（target@2 V）
  在 shifted 解释下偏离承诺 +0.1623 µm（>0.075）且旧足迹不覆盖 target
  [0.44,0.58]，转独立物理标尺；唯一保基准补测选 `narrow_left@2 V`
  （9 s ≤ 18 s，均值分离 0.151 µm、倾斜分离 0.470），其结果决定移位工位去向；
  `repeat_charge` 无判别力（电荷证据唯一且两解释相同），`reclamp_far` 失基准且
  22 s 超期，须另开检修单。
- **guard_stage**：`press-fit` 窗口跨 t=0.8 降档，按窗口/证据时效拆分放行
  [0.2,0.7] 高励磁段，尾段需按时同接线观测；`align-long` 全在携带段且正/反支路
  对阈值 0.65 给出相反结论、缺同接线数值证据，整段转独立标尺；guard_B 资料只属于
  reclamped 夹具（允许电荷域 [−0.22,0.83]），不与 retained/guard_A 混用。

## AddressSanitizer

`cmake` 默认同时构建 `calib_review_asan`（`-fsanitize=address,undefined`）。
CTest 的 `asan_review_paths / asan_verify_a / asan_verify_b` 通过
`tests/asan_run.sh` 运行；该包装器会识别本 WSL2/容器内核上 ASan 运行时偶发的
**启动期裸 SIGSEGV 且无任何 Sanitizer 报告**（最小 ASan hello-world 同样会
~10–20% 概率触发），仅对这种环境性启动失败重试；一旦出现真实
`AddressSanitizer/UndefinedBehaviorSanitizer` 诊断则立即失败。四个要求路径
（两份基准工况、浮置护环降档、证据不足转独立标尺）在 ASan 下的成功运行均无
Sanitizer 诊断。
