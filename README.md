# NucMutInt

[![CI](https://github.com/Scorpion1020/NucMutInt/actions/workflows/ci.yml/badge.svg)](https://github.com/Scorpion1020/NucMutInt/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C.svg)](https://en.cppreference.com/w/cpp/17)

**English** | [简体中文](README_CN.md)

**NucMutInt** is a lightweight C++ command-line tool for **in-silico nucleic acid base mutation** and **protein–nucleic acid interaction difference analysis**.

Given a protein–DNA/RNA complex in PDB format, NucMutInt replaces specified nucleotide bases in place while preserving the sugar-phosphate backbone, checks for steric clashes, evaluates **protein–nucleic acid interface energy changes ($\Delta E$) with residue-level decomposition**, and optionally invokes [PLIP](https://github.com/pharmai/plip) to compare non-covalent interactions before and after mutation into a structured Markdown report.

## Why NucMutInt?

- **End-to-End Single-Command Workflow**: Combines in-place base mutation, steric clash detection, physics-based interface energy scoring, dual PLIP runs, and XML diffing into one CLI call—eliminating manual glue scripts between separate modeling and profiling tools.
- **Ultra-Lightweight & Fast**: Pure C++17 with minimal dependencies (header-only Eigen + bundled TinyXML-2). Compiles in seconds; exact bounding-sphere spatial pruning keeps full-complex energy scoring in the **~2 ms** range.
- **Honest, Practical Support for Modified Nucleotides (`HETATM`)**:
  - Preserves PDB v3.3 element columns and remaps `CONECT` bond records (including on temporary PLIP ligand chains) to improve OpenBabel bond-order/aromaticity perception.
  - Uses explicit safe fallback (`charge = 0`, `hbond = None`) for unparameterized `HETATM` residues instead of fabricating electrostatics, and supports importing custom GAFF2/AM1-BCC/RESP parameters via `--params <file>`.
- **Interpretable, Quantitative Output**: Reports exact residue-level $\Delta E$ breakdowns (`vdW`, `Elec`, `H-Bond`, `Solv`), local nucleic-acid steric `vdW`, distances/angles, and clash warnings—ideal for rapid mutational screening and binding-site inspection.

## Features

- **In-place DNA/RNA base mutation**: Replaces target bases (`A`, `C`, `G`, `T`, `U`) using rigid-body geometric alignment:
  1. Aligns the template base plane normal ($n_2$) to the original base plane normal ($n_1$) via rotation $R_1$.
  2. Projects the glycosidic bond vectors onto the base plane and applies an in-plane rotation $R_2$ around $n_1$.
  3. Translates the rotated base to the original `C1'` anchor while keeping backbone atoms intact.
- **Physics-based interface energy scoring (`src/EnergyScorer.hpp`)**: Heavy-atom united-atom scoring (kcal/mol) accelerated by exact residue bounding-sphere pruning:
  - **$E_{\text{vdW}}$**: Shifted AMBER LJ 12-6 potential with $C^1$ linear soft-core repulsion below $0.75\,R_{\min,ij}$ (capped at `+10 kcal/mol` per pair to prevent rigid-clash blow-ups).
  - **$E_{\text{elec}}$**: Distance-dependent dielectric Coulomb potential ($\varepsilon(r)=4r$) with charge-conserving united-atom partial charges (neutral AAs = `0.0 e`, Arg/Lys = `+1.0 e`, Asp/Glu = `-1.0 e`, internal nucleotides = `-1.0 e`).
  - **$E_{\text{hbond}}$**: Directional heavy-atom D–A 12-10 hydrogen-bond potential ($r_0 = 2.90\text{ Å}$, cutoff `3.6 Å`).
  - **$E_{\text{solv}}$**: Lazaridis–Karplus EEF1 Gaussian implicit desolvation term (cutoff `6.0 Å`).
  - Outputs global $\Delta E$, mutated-site breakdown (plus local NA internal `vdW`), and Top-10 protein interface residue contributions.
- **Multi-chain & multi-region support**: Mutate single positions or contiguous segments across one or more chains in a single command.
- **Non-standard `HETATM` residue handling**: Supports mutating modified nucleotides (via `--het-align <sugar>:<base>` or interactive prompt), preserves PDB v3.3 element columns and `CONECT` records, handles temporary chain duplication for PLIP without polluting the final diff, and accepts custom FF parameters via `--params`.
- **Automated interaction diff**: Parses PLIP XML reports and summarizes lost/gained interactions across 6 categories:
  - Hydrogen bonds (`hydrogen_bonds`)
  - $\pi$-stacking (`pi_stacks`)
  - $\pi$-cation interactions (`pi_cation_interactions`)
  - Salt bridges (`salt_bridges`)
  - Hydrophobic interactions (`hydrophobic_interactions`)
  - Water bridges (`water_bridges`)
- **Steric clash check**: Automatically scans mutated base heavy atoms against neighboring protein/nucleic acid atoms using Bondi van der Waals radii ($d < 0.70 \times (R_1 + R_2)$) and reports potential clashes.
- **Markdown tabular report**: Always outputs `<mutated_pdb>_outputFolder/report.md` (even when `--no-plip` is used or PLIP is absent) containing clash warnings, interface energy tables, non-standard parameter notices, and PLIP interaction diffs.

## Directory Structure

```text
NucMutInt/
├── CMakeLists.txt
├── LICENSE
├── Makefile
├── README.md
├── data/
│   ├── nucleicacid.dat        # Standard base heavy-atom & C1' coordinates (A/C/G/T/U)
│   └── nonstandard_example.dat# Custom FF parameter template (P2U, EDA)
├── examples/
│   ├── 1emh.pdb               # Public RCSB PDB example (Uracil-DNA glycosylase + DNA)
│   └── sample_report.md       # Sample interaction diff report
├── src/
│   ├── Structure.hpp          # Shared PDB parser/writer (element col + CONECT preservation)
│   ├── EnergyScorer.hpp       # Heavy-atom interface energy scorer & spatial pruning
│   ├── HelixFromTmpl.cpp      # Geometric base replacement, clash check, CLI entry point
│   └── PNI_Calculate.hpp      # PLIP runner, XML parser, interaction diff & Markdown writer
└── third_party/
    └── tinyxml2/              # Bundled TinyXML-2 (zlib license)
```

## Dependencies

- **C++17 compiler** (`g++ >= 8` or `clang++ >= 7`)
- **Eigen 3** (`>= 3.3`, header-only linear algebra library)
- **PLIP** (external runtime tool on `PATH`, required for interaction analysis; base mutation still runs without PLIP)

### Installing Dependencies (Ubuntu / Conda)

```bash
# Ubuntu / Debian
sudo apt-get install g++ cmake libeigen3-dev

# PLIP via Conda (recommended)
conda create -n plip python=3.9
conda activate plip
conda install -c conda-forge openbabel plip
```

## Build

### Option 1: CMake (Recommended)

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

### Option 2: Makefile

```bash
make EIGEN_INC=/usr/include/eigen3
```

## Usage

```bash
./build/NucMutInt <pdb_file> (<chainID> <resID_begin> <resID_end> <sequence>) ... [options]
```

Options:
- `--params <file>`: Load custom FF parameters for non-standard residues (see `data/nonstandard_example.dat`).
- `--cutoff <float>`: Non-bonded interaction cutoff in Å (default: `10.0`).
- `--het-align <sugar>:<base>`: Non-interactive glycosidic bond atoms for `HETATM` replacement (e.g. `C1':C5`).
- `--no-plip`: Skip external PLIP execution (pure C++ mutation + clash + energy mode).
- `--no-energy`: Skip interface energy evaluation.

### Examples

Mutate residues 2–6 on chain `B` of `examples/1emh.pdb` to `ACGAT`:

```bash
./build/NucMutInt examples/1emh.pdb B 2 6 ACGAT
```

Mutate the modified `P2U` nucleotide (`B:5`) to `A` with custom FF parameters (no PLIP required):

```bash
./build/NucMutInt examples/1emh.pdb B 5 5 A --het-align "C1':C5" --params data/nonstandard_example.dat --no-plip
```

Mutate multiple chains in one run:

```bash
./build/NucMutInt complex.pdb A 1 8 ACGTACGT B 10 12 CGT
```

### Benchmark Note (`examples/1emh.pdb`, `P2U:B:5 -> DA:B:5`)

With custom `P2U` parameters loaded (`--params data/nonstandard_example.dat`), exact bounding-sphere pruning evaluates **541/4,237** residue pairs (**87.2% pruned**) in **~2.4 ms**, capturing $\Delta E_{\text{total}} = +168.18\text{ kcal/mol}$ ($\Delta E_{\text{vdW}} = +154.82$, $\Delta E_{\text{elec}} = +3.96$, $\Delta E_{\text{hb}} = +3.21$, $\Delta E_{\text{solv}} = +6.19$) and flagging active-site residues `TYR:A:147` (`+105.90`), `ASP:A:145` (`+48.71`), and `ASN:A:204` (`+7.44`, `dHBond = +1.08`).

### Outputs

- `<stem>_<chain>_<begin>_<end>_<seq>.pdb`: Mutated complex structure.
- `<mutated_pdb>_outputFolder/original/report.xml`: PLIP report for the wild-type structure.
- `<mutated_pdb>_outputFolder/mutated/report.xml`: PLIP report for the mutated structure.
- `<mutated_pdb>_outputFolder/report.md`: Markdown summary of lost and gained interactions (see [examples/sample_report.md](examples/sample_report.md)).

## License & Third-Party Notices

This project is licensed under the **MIT License** — see the [LICENSE](LICENSE) file for details.

### Third-Party Dependencies & Acknowledgments

- **PLIP (Protein-Ligand Interaction Profiler)** — Licensed under **GPL-2.0**. PLIP is invoked as an external command-line dependency and is not distributed in this repository. Please install PLIP separately and cite:
  > Adasme MF, Linnemann KL, Bolz SN, Kaiser F, Salentin S, Haupt VJ, Schroeder M. *PLIP 2021: expanding the scope of the protein-ligand interaction profiler to DNA and RNA.* Nucleic Acids Research, 2021, 49(W1): W530–W534.
- **Eigen** — Licensed under **MPL-2.0**. Required at build time as an external header-only dependency.
- **TinyXML-2** — Licensed under the **zlib License**. Bundled under `third_party/tinyxml2/` with its original license notice preserved.
- **Example Structure (`examples/1emh.pdb`)** — Publicly available crystal structure from the [RCSB Protein Data Bank](https://www.rcsb.org/structure/1EMH) (PDB ID: `1EMH`).
