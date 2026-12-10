# 高阶双材料瞬态导热求解（C++20 + Windows/MSVC）

一维、两段均匀材料、带界面接触热阻的瞬态导热求解器。两个窄余弦热源可分别位于
界面两侧、单侧开启或双侧同时开启。界面采用**单一共享通量**的保守耦合：

- 界面热流 `q = (T_L − T_R) / (Δx₁/(2k₁) + Rc + Δx₂/(2k₂))`，同一 `q`
  同时用于左侧单元的右界面和右侧单元的左界面，因此“界面流出的热量”与
  “另一侧流入的热量”严格相等（离散上为同一个数）。
- 接触热阻造成的温差跳跃 `ΔT_jump = q·Rc` 被**原样保留**，不会为了让界面
  温度连续而被消掉；`Rc=0` 时跳跃自然为 0。

空间离散为单元中心保守有限体积：内部面使用四阶保守面通量
`G_{i+1/2} = (5/4)(T_{i+1}−T_i)/h − (1/12)(T_{i+2}−T_{i−1})/h`，
其散度即标准四阶五点 Laplacian；Dirichlet 边界用“边界值 + 最近四个单元”
的四阶拉格朗日外推鬼单元闭合；材料界面相邻面退化为二阶两点通量。
时间推进为经典四阶 RK4，步长按 `dt = cfl·min(Δx)²/max(α)` 自动取（`cfl=0.4`）。
定常算例用同一套二阶保守网络 + Thomas 算法直接求解，并与串联热阻解析解对比。

## 目录

```
src/heat_solver.hpp / heat_solver.cpp   求解器（网格、高阶FV、RK4、定常TDMA、指标、RSS、收敛自检）
src/main.cpp                            命令行入口
tools/gen_cases.py                      造数脚本：由参数生成 5 种组合的 .cfg + manifest.json
tools/ref_fine.py                       独立细网格参考（Python 二阶FV + 隐式Euler + TDMA）
tools/run_acceptance.py                 验收编排：跑全部算例、比对阈值、出报告
build.bat                               用本机 MSVC 构建 release（cl /std:c++20 /EHsc /O2）
build_asan.bat                          可选 ASan 构建（/Zi /fsanitize=address）
run.bat                                 运行单个算例/自检的便捷封装
run_asan.bat                            在 vcvars 环境下运行 ASan 版本
run_all.bat                             一键：构建 → 造数 → 全量验收
cases/                                  生成的参数文件（gen_cases.py 产出，可随时重新生成）
results/                                指标 JSON、剖面 CSV、验收报告（运行后生成）
```

## Windows 构建与运行命令（本机已验证）

环境：Windows、PowerShell 5、Visual Studio 2022 Build Tools（MSVC 14.44 /
cl 19.44）、Python 3.12（仅验收脚本用标准库 + numpy）。无需联网、不安装任何东西、
不使用 Docker/WSL。

在项目根目录 `attempt-1` 下：

```bat
:: 1) 构建（脚本内部先 call vcvars64.bat 再 cl）
build.bat

:: 2) 生成/刷新 5 个本地算例参数（不包含任何预制温度场）
python tools\gen_cases.py

:: 3) 一键全量验收（等价于下面的分步）
run_all.bat

:: 或分步运行
build\heat_solver.exe convergence --out results\convergence.json
build\heat_solver.exe run cases\c5_dual_source.cfg --out-json results\c5_metrics.json --out-profile results\c5_profile.csv
python tools\ref_fine.py c1_homogeneous_norc c4_single_source c5_dual_source
python tools\run_acceptance.py
```

也可直接在 cmd.exe 中按题目给定方式：

```bat
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
cl /std:c++20 /EHsc /O2 /DNOMINMAX src\main.cpp src\heat_solver.cpp /Fe:build\heat_solver.exe /Fo:build\ /link psapi.lib
```

ASan（可选，本机已构建并运行通过；Windows MSVC ASan 不支持 leak 检测，故未启用
`detect_leaks`）：

```bat
build_asan.bat
run_asan.bat            :: 跑 convergence 与 c5 全流程（218803 步），无任何 ASan 报告
```

## 五个输入组合（两段均匀材料，参数由 gen_cases.py 定义）

共同几何/材料：`L1=L2=0.02 m`；材料1 `k=40, ρ=7800, cp=450`；
材料2 `k=15, ρ=2700, cp=900`；初温与两端边界均 300 K（定常算例边界改为
360/300 K 以产生可核验的串联温差）。窄源为余弦平方型、半宽 2 mm、单位面积强度
300 W/m²，源1 中心 x=8 mm（界面左侧），源2 中心 x=32 mm（界面右侧）。

| 用例 | 组合 | 关键设置 |
|---|---|---|
| `c1_homogeneous_norc` | 均质、无热阻 | 两侧材料参数相同、`Rc=0`，双源同开 |
| `c2_steady_finite_rc` | 定常、有限热阻 | `Rc=2e-4 m²K/W`，边界 360/300 K，无源 |
| `c3_steady_zero_rc` | 定常、零热阻 | `Rc=0`（两侧 k 不同），边界 360/300 K，无源 |
| `c4_single_source` | 仅一侧窄热源 | 只开源1（左侧），`Rc=2e-4`，t=120 s |
| `c5_dual_source` | 两侧同时开窄热源 | 源1+源2，`Rc=2e-4`，t=120 s（题目主算例） |

另有 `mem800k` 内存探针：`n1=n2=400000`（共 80 万格），只跑 64 步以测量
峰值工作集；网格与热源同样由参数生成。

验收不读取任何预制温度场：C++ 与 Python 细网格都从 `cases/manifest.json` 的
同一组参数各自重新生成网格和热源；“独立细网格”是另一份独立实现
（二阶 FV + 隐式 Euler + TDMA，每材料 640 格、`dt=0.05 s`）。

## 验收阈值与本机实测结果（27/27 PASS）

`python tools\run_acceptance.py` 自动执行并写出
`results/acceptance_report.md` 与 `results/acceptance_status.json`。
最近一次本机运行结果：

- **平滑空间收敛（均质板解析解）**：周期模态四阶模板观测阶
  3.994 / 3.999 / 4.000 / 4.000；Dirichlet 特征模态（四阶鬼单元闭包）
  3.967 / 3.984 / 3.992 / 3.995，均 ≥ 3 阶，误差随加密单调下降。
- **定常双材料串联热阻**（c2，有限 Rc）：
  `q_num = q_an = 29508.196721 W/m²`（相对差 3.6e-13）；
  界面跳跃 `5.901639 K = q·Rc`，与解析解差 2e-12 K，跳跃保留；
  左右两侧报告的界面通量完全相同（差 0）。
- **定常零热阻**（c3）：`q = 32727.272727 W/m²` 对解析解相对差 3e-13，
  界面跳跃 0。
- **界面热量守恒（c5 子域账目独立反算）**：由材料1子域能量账反推的界面累计热
  `-2412.7683 J/m²` 与材料2子域反推值、求解器共享通量累计值三者一致
  （相对残差 ≤ 3.5e-10）；全局能量平衡相对残差约 1e-9（优化版）。
- **瞬态双源 vs 独立细网格（c5）**：每个开启源的峰温差 ≤ 2.8e-5 K
  （限 0.2 K）；峰位差 ≤ 0.24 个细格（限 2 个细格；峰位用统一的
  峰帽加权质心稳健估计，避免宽平顶峰 argmax 抖动）；
  界面累计热量相对差 `6.6e-6`（限 0.5%）；全剖面 L∞ ≤ 4.4e-6 K。
  c4（单源）与 c1（均质）同样满足全部阈值。
- **80 万格内存**：`mem800k` 峰值 RSS **98.8 MiB**（限 176 MiB）。
- **ASan**：ASan 构建对 convergence 与 c5（218803 步）运行退出码 0，
  无 address/heap-buffer/use-after-free 报告；ASan 下 c5 数值结果与
  优化版逐位一致。Windows MSVC ASan 不支持 leak 检测，故未运行泄漏检查。

## 说明与限制

- 仅使用本机已配置工具（MSVC Build Tools、Python 3.12、numpy 1.26）；
  未安装任何缺失组件，未使用 Docker/WSL。
- 数值模型为一维（沿界面法向）。题目给出的解析核验（均质板解析解、
  一维定常串联热阻）本身都是一维解，故主求解器按一维实现；窄热源为
  沿厚度方向的余弦平方体积源。
- `results/` 与 `build*/` 为生成物，已在 `.gitignore` 忽略；删除后用
  `run_all.bat` 可完整复现上述全部数字（C++ c5 约 1.5 s，全量验收约数秒
  至十几秒；ASan 的 c5 约 30 s）。
