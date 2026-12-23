# NucMutInt

[![CI](https://github.com/Scorpion1020/NucMutInt/actions/workflows/ci.yml/badge.svg)](https://github.com/Scorpion1020/NucMutInt/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C.svg)](https://en.cppreference.com/w/cpp/17)

[English](README.md) | **简体中文**

**NucMutInt** 是一个轻量级 C++ 命令行工具，用于**核酸原位碱基突变（in-silico mutation）**与**蛋白–核酸相互作用差异分析**。

输入蛋白–DNA/RNA 复合物的 PDB 结构后，NucMutInt 会在保留糖磷酸骨架的前提下原位替换指定碱基，自动检测空间位阻，计算**蛋白–核酸界面物理能量变化（$\Delta E$）与残基级分解**，并可选调用 [PLIP](https://github.com/pharmai/plip) 对比突变前后的非共价相互作用变化，导出结构化的 Markdown 分析报告。

## 为什么选择 NucMutInt？

- **端到端一键闭环**：将“原位碱基突变 → 空间位阻检测 → 界面能量打分 → 野生型/突变型 PLIP 分析 → XML 差异汇总”收口为单条命令，免去在多个建模与分析工具之间手工写脚本拼接的繁琐流程。
- **极度轻量、毫秒级评分**：纯 C++17 实现，仅依赖头文件库 Eigen 与内置 TinyXML-2；采用精确残基包围球剪枝加速，全复合物能量评估仅需 **~2 ms**。
- **严谨且实用的非标准修饰核苷酸（`HETATM`）兼容**：
  - 规范写出 PDB v3.3 元素列并重映射保留 `CONECT` 键连（含临时 PLIP 配体链内部键连），提升 OpenBabel 对修饰碱基键级与芳香性的感知准确度；
  - 对未参数化的 `HETATM` 残基显式回退至元素级 LJ/EEF1（强制 `charge = 0`、`hbond = None`）并告警，避免虚构静电能；同时提供 `--params <file>` 支持导入外部 GAFF2/AM1-BCC/RESP 参数。
- **结果直观可解释**：直接给出全局与残基级 $\Delta E$ 四项分解（`vdW`/`Elec`/`H-Bond`/`Solv`）、相互作用增删清单、键长/角度几何参数及范德华碰撞告警。

## 主要特性

- **原位 DNA/RNA 碱基替换**：基于刚体几何变换替换目标碱基（`A`、`C`、`G`、`T`、`U`）：
  1. 计算原始碱基平面法向量 $n_1$ 与模板碱基平面法向量 $n_2$，通过旋转矩阵 $R_1$ 对齐碱基平面；
  2. 将糖苷键向量投影至碱基平面，绕法向量 $n_1$ 旋转 $R_2$ 对齐糖苷键方向；
  3. 以原 `C1'` 原子为锚点平移新碱基，完整保留糖磷酸骨架原子。
- **物理界面能量打分引擎（`src/EnergyScorer.hpp`）**：基于重原子（united-atom）统一尺度（kcal/mol）与精确残基包围球剪枝加速：
  - **$E_{\text{vdW}}$**：势能平移 AMBER LJ 12-6 势，在 $0.75\,R_{\min,ij}$ 以下启用 $C^1$ 线性软排斥并封顶 `+10 kcal/mol`，防止刚体替换局部碰撞导致数值爆炸；
  - **$E_{\text{elec}}$**：距离依赖介电库仑势（$\varepsilon(r)=4r$），内置电荷严格守恒的重原子等效电荷表（中性氨基酸 `0.0 e`、Arg/Lys `+1.0 e`、Asp/Glu `-1.0 e`、内部核苷酸 `-1.0 e`）；
  - **$E_{\text{hbond}}$**：重原子 D–A 12-10 方向性氢键势（$r_0 = 2.90\text{ Å}$，截断 `3.6 Å`）；
  - **$E_{\text{solv}}$**：Lazaridis–Karplus EEF1 高斯隐式去溶剂化项（截断 `6.0 Å`）。
  - 输出整体 $\Delta E$、被突变位点明细（含局部核酸内部 `vdW`）及 Top-10 贡献蛋白残基分解。
- **多链与多区域支持**：单条命令即可同时对一条或多条核酸链的单个/连续位点进行突变。
- **非标准 `HETATM` 残基支持**：支持 `--het-align <sugar>:<base>` 或交互式指定糖苷键对齐原子，规范保留元素列与 `CONECT` 键连，自动构造临时链供 PLIP 解析并去重，并支持通过 `--params` 导入自定义力场参数。
- **相互作用自动对比**：解析 PLIP 生成的 XML 报告，按以下 6 类相互作用统计缺失（Lost）与新增（Gained）的相互作用：
  - 氢键（`hydrogen_bonds`）
  - $\pi$-堆积（`pi_stacks`）
  - $\pi$-阳离子相互作用（`pi_cation_interactions`）
  - 盐桥（`salt_bridges`）
  - 疏水相互作用（`hydrophobic_interactions`）
  - 水桥（`water_bridges`）
- **空间位阻（Steric Clash）检测**：突变完成后自动基于 Bondi 范德华半径扫描新碱基重原子与周边蛋白/核酸原子的距离（$d < 0.70 \times (R_1 + R_2)$），在终端和报告中提示潜在碰撞。
- **Markdown 表格化报告**：无论是否运行 PLIP，均生成 `<mutated_pdb>_outputFolder/report.md`，以表格形式展示位阻告警、界面能量对比/分解、非标准参数提示及 6 类相互作用变化。

## 目录结构

```text
NucMutInt/
├── CMakeLists.txt
├── LICENSE
├── Makefile
├── README.md                  # 英文说明
├── README_CN.md               # 中文说明
├── data/
│   ├── nucleicacid.dat        # 标准碱基重原子及 C1' 模板坐标（A/C/G/T/U）
│   └── nonstandard_example.dat# 非标准碱基自定义参数示例（P2U、EDA）
├── examples/
│   ├── 1emh.pdb               # 公开 RCSB PDB 测试样例（Uracil-DNA 糖基化酶 + DNA）
│   └── sample_report.md       # 相互作用差异报告样例
├── src/
│   ├── Structure.hpp          # 公共 PDB 读写（规范元素列 + CONECT 保留）
│   ├── EnergyScorer.hpp       # 重原子界面物理能量打分与空间剪枝引擎
│   ├── HelixFromTmpl.cpp      # 刚体碱基替换、位阻检测、命令行入口
│   └── PNI_Calculate.hpp      # PLIP 调用、XML 解析、差异对比与 Markdown 导出
└── third_party/
    └── tinyxml2/              # 内置 TinyXML-2（zlib 协议）
```

## 环境依赖

- **C++17 编译器**（`g++ >= 8` 或 `clang++ >= 7`）
- **Eigen 3**（`>= 3.3`，仅头文件线性代数库）
- **PLIP**（外部运行时工具，需在 `PATH` 中可用；未安装 PLIP 时仍可单独完成碱基突变并输出 PDB）

### 安装依赖（Ubuntu / Conda）

```bash
# Ubuntu / Debian
sudo apt-get install g++ cmake libeigen3-dev

# 通过 Conda 安装 PLIP（推荐）
conda create -n plip python=3.9
conda activate plip
conda install -c conda-forge openbabel plip
```

## 编译方式

### 方式一：CMake（推荐）

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

### 方式二：Makefile

```bash
make EIGEN_INC=/usr/include/eigen3
```

## 使用方法

```bash
./build/NucMutInt <pdb_file> (<chainID> <resID_begin> <resID_end> <sequence>) ... [options]
```

可选参数：
- `--params <file>`：加载非标准残基自定义力场参数（格式见 `data/nonstandard_example.dat`）。
- `--cutoff <float>`：非键相互作用截断半径，单位 Å（默认 `10.0`）。
- `--het-align <sugar>:<base>`：非交互指定 `HETATM` 糖苷键对齐原子（如 `C1':C5`）。
- `--no-plip`：跳过外部 PLIP 调用（纯 C++ 突变 + 位阻 + 能量打分模式）。
- `--no-energy`：跳过界面能量评估。

### 运行示例

将 `examples/1emh.pdb` 中 `B` 链第 2–6 位碱基突变为 `ACGAT`：

```bash
./build/NucMutInt examples/1emh.pdb B 2 6 ACGAT
```

导入自定义 `P2U` 参数，将修饰碱基 `B:5` 突变为 `A`（跳过 PLIP）：

```bash
./build/NucMutInt examples/1emh.pdb B 5 5 A --het-align "C1':C5" --params data/nonstandard_example.dat --no-plip
```

单次命令同时突变多条链：

```bash
./build/NucMutInt complex.pdb A 1 8 ACGTACGT B 10 12 CGT
```

### 实测基准（`examples/1emh.pdb`，`P2U:B:5 -> DA:B:5`）

加载 `data/nonstandard_example.dat` 后，残基包围球剪枝仅需评估 **541/4,237** 对残基（**剪枝率 87.2%**），耗时约 **2.4 ms**；算出界面能量变化 $\Delta E_{\text{total}} = +168.18\text{ kcal/mol}$（`vdW +154.82`、`Elec +3.96`、`H-Bond +3.21`、`Solv +6.19`），并精准定位活性口袋关键残基 `TYR:A:147`（`+105.90`）、`ASP:A:145`（`+48.71`）与 `ASN:A:204`（`+7.44`，`dHBond = +1.08`）。

### 输出文件

- `<stem>_<chain>_<begin>_<end>_<seq>.pdb`：突变后的复合物 PDB 结构。
- `<mutated_pdb>_outputFolder/original/report.xml`：野生型结构的 PLIP 分析结果。
- `<mutated_pdb>_outputFolder/mutated/report.xml`：突变型结构的 PLIP 分析结果。
- `<mutated_pdb>_outputFolder/report.md`：相互作用变化汇总报告（样例见 [examples/sample_report.md](examples/sample_report.md)）。

## 开源协议与第三方声明

本项目采用 **MIT License** 开源，详见 [LICENSE](LICENSE)。

### 第三方依赖与致谢

- **PLIP (Protein-Ligand Interaction Profiler)** — 采用 **GPL-2.0** 协议。本项目仅通过命令行调用用户本地安装的 PLIP，不包含或分发 PLIP 源码。使用 PLIP 请参考并引用：
  > Adasme MF, Linnemann KL, Bolz SN, Kaiser F, Salentin S, Haupt VJ, Schroeder M. *PLIP 2021: expanding the scope of the protein-ligand interaction profiler to DNA and RNA.* Nucleic Acids Research, 2021, 49(W1): W530–W534.
- **Eigen** — 采用 **MPL-2.0** 协议，作为外部头文件构建依赖引入。
- **TinyXML-2** — 采用 **zlib License**，内置于 `third_party/tinyxml2/` 并保留原始版权声明。
- **测试结构（`examples/1emh.pdb`）** — 来自公开数据库 [RCSB Protein Data Bank](https://www.rcsb.org/structure/1EMH)（PDB ID: `1EMH`）。
