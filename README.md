# Knotergy: Pseudoknotted RNA Secondary Structure Energy Evaluator

> **Compute Gibbs free energy for RNA secondary structures, including pseudoknots**

[![GitHub release](https://img.shields.io/github/v/release/TheCOBRALab/Knotergy)](https://github.com/TheCOBRALab/Knotergy/releases)

Knotergy is a **C++ bioinformatics tool** for calculating the **Gibbs free energy (ΔG)** of RNA secondary structures, **including pseudoknots**.\
For non-pseudoknotted motifs, it uses the energy functions of [ViennaRNA](https://www.tbi.univie.ac.at/RNA/), or the parameters and rules of [RNAstructure](https://rna.urmc.rochester.edu/RNAstructure.html)'s `efn2`.\
Pseudoknots use the Dirks-Pierce model (DP09 parameters by default). Modified bases such as m6A and pseudouridine are supported.

## System Requirements

### Supported Operating Systems

- **Linux (64-bit)**
- **macOS (64-bit)**

## Install Knotergy via Conda

```
conda install cobralab::knotergy
conda activate
```

## Instructions to compile Knotergy locally

### Software Requirements

- **CMake** ≥ 3.15

---

## 1. Install CMake

Knotergy requires **CMake ≥ 3.15**.

If you have it installed, check your current version:

```bash
cmake --version
```

## How to install

### Linux

```bash
sudo apt update
sudo apt install cmake
```

### macOS

Install [Homebrew](https://brew.sh/) first, then:

```bash
brew install cmake
```

---

## 2. Download & Build Knotergy

### Clone the repository

```bash
git clone https://github.com/TheCOBRALab/Knotergy.git
cd Knotergy
```

Alternatively, download the zip:

```bash
curl -L -O https://github.com/TheCOBRALab/Knotergy/archive/refs/heads/main.zip
unzip main.zip
cd Knotergy-main
```

### Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release; cmake --build build --parallel
```

**Build Types:**

- **Release:** Most optimized
- **Debug:** Slower but catches hard to spot bugs (e.g. overflow)
- **Strict:** Same as Debug, but treats warnings as errors

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release; cmake --build build --parallel
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug; cmake --build build --parallel
cmake -S . -B build -DCMAKE_BUILD_TYPE=Strict; cmake --build build --parallel
```

**Build, Style, Test (one liner):**

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug; cmake --build build --parallel; cmake --build build --target format; cd build; ctest --output-on-failure; cd ..
```

---

## 3. Usage

```bash
./build/Knotergy [flags]
```

Show all available options:

```bash
./build/Knotergy --help
```

---

## Examples

### Sequence + structure

```bash
./build/Knotergy -s AAAAUUU -r "((...))"
```

---

### Modified bases

```bash
# Use default modified base parameters
./build/Knotergy -s 6AAAUUU -r "((...))" -m

# Use a specific parameter file
./build/Knotergy -s 6AAAUUU -r "((...))" -m "./params/modified_bases/rna_mod_m6A_parameters.json"

# Use multiple parameter files
./build/Knotergy -s 6AAAUUU -r "((...))" \
  -m "./params/modified_bases/rna_mod_m6A_parameters.json" \
  -m "./params/modified_bases/rna_mod_pseudouridine_parameters.json"

# Use all parameter files in a directory
./build/Knotergy -s 6AAAUUU -r "((...))" -m "./params/modified_bases/"
```

---

### RNAstructure parameters

```bash
# Use the default set, turner2004
./build/Knotergy -s GGACAAAAGUCC -r "((((....))))" -EM RS

# Use a parameter set from params/RNAstructure/
./build/Knotergy -s GGACAAAAGUCC -r "((((....))))" -P "./params/RNAstructure/turner2004"

# Add its modified bases
./build/Knotergy -s GG6CAAAAGUCC -r "((((....))))" -P "./params/RNAstructure/turner2004" -m
```

---

### Input / output

```bash
# Read from input file
./build/Knotergy -i ./templates/sample_input.fa

# Write output to file
./build/Knotergy -i ./templates/sample_input.fa > output.txt

# Evaluate the entries of a file with 4 threads
./build/Knotergy -i ./templates/sample_input.fa -j 4

# Show the energy of every loop, and of every band of a pseudoknot
./build/Knotergy -i ./templates/sample_input.fa -v 2
```

---

### RNA written with T

```bash
./build/Knotergy -s GG6CTTCGGTCC -r "((((....))))" -m --convertTtoU
```

Use `--convertTtoU` if the sequences of your RNA have T instead of U. Without it, T still pairs like U, but
ViennaRNA's special hairpins (e.g. `CUUCGG`) and the modified base parameters are written with U, so they
are not found and the energy differs. RNAstructure's parameters read T as U by themselves.

---

### Pseudoknot energy rounding

Use `-e` or `--round` to control rounding of **individual pseudoknot stacking and internal-loop energy contributions after their pseudoknot multipliers are applied**. Rounding occurs before these contributions are added to the total energy. Other energy terms are not affected.

```bash
./build/Knotergy -i input.fa -e        # Banker's rounding
./build/Knotergy -i input.fa -e 2      # Round to nearest
./build/Knotergy -i input.fa -e2       # Compact form
./build/Knotergy -i input.fa --round 3
```

| Value | Method                                         |
| ----: | ---------------------------------------------- |
|   `0` | No rounding *(used by HotKnots)*               |
|   `1` | Banker's rounding *(used by HFold and Knotty)* |
|   `2` | Round to nearest integer                       |
|   `3` | Round down (`floor`)                           |
|   `4` | Round up (`ceil`)                              |
|   `5` | Truncate toward zero                           |


Without `-e`, no rounding is applied. Using `-e` without a value selects Banker's rounding.

---

## Command-line options

### 🔧 General options

- `-h`, `--help`  
  Show this help message and exit

- `-V`, `--version`  
  Print version information and exit

- `-v`, `--verbose [0-2]`  
  Show the energy of every loop (`1`, the same as `-v` without a value). `2` also shows the bands of every
  pseudoknot. (default: `0`)

- `-j`, `--jobs <n>`  
  Evaluate the entries of an input file with `n` threads (default: `1`). Needs OpenMP when Knotergy is
  built. With `-v`, the entries are evaluated one by one.

- `--show-input`
  Shows input sequence and structure in output

- `--disable-cache`
  Disables saving and loading cache files for ViennaRNA parameters

---

### 📥 Input options

- `-s`, `--sequence`  
  RNA sequence input

- `-r`, `--structure`  
  RNA secondary structure (dot-bracket notation)

- `-i`, `--input`  
  Input file in FASTA format (see `templates/sample_input.fa`)

- `--convertTtoU`, `--convertUtoT`  
  Convert T to U, or U to T, in every input sequence (see [RNA written with T](#rna-written-with-t))

---

### ⚙️ Parameter files

- `-P`, `--paramFile`  
  ViennaRNA parameter file, or the folder of an RNAstructure set
  (default: `params/ViennaRNA/rna_DirksPierce09.par`, or `params/RNAstructure/turner2004` with `-EM RS`)

- `-EM`, `--EnergyModel <VR|RS>`  
  Energy model for everything but pseudoknots: ViennaRNA (`VR`, default) or RNAstructure (`RS`). Not
  needed with `-P`, where a file means ViennaRNA and a folder RNAstructure.

- `-k`, `--pk-paramFile`  
  Pseudoknot parameter file (default: `params/pseudo/rna_pk_DirksPierce09.json`)

- `-m`, `--mod-params`  
  Modified base parameters of the same type as `-P` (ViennaRNA: file(s) or directory; RNAstructure: folder(s) of a set).
  Without a value, all modified bases that come with Knotergy.

---

### 🧪 Calculation options

* `-e`, `--round [0-5]`
  Select how pseudoknot stacking and internal-loop energy contributions are rounded after applying their pseudoknot multipliers. Use `0` for no rounding, `1` for Banker's rounding, or `2`–`5` for the other supported methods. (default 0)


- `-d`, `--dangles [0-4]`  
  Dangle model to use with ViennaRNA parameters (default: `2`). `0`–`3` are ViennaRNA's and
  match RNAeval. `4` is full coaxial stacking as in RNAstructure: flush and mismatch-mediated stacks, in
  external and multibranch loops. Unlike `3`, it keeps the terminal AU/GU penalties in
  multibranch loops.

- `-T`, `--temp`  
  Calculate energies at set temperature (default 37°C)

- `--salt`  
  Salt concentration in mol/L (default: `1.021`). ViennaRNA's model only: it does not change energies with
  RNAstructure parameters.

---

## Using Knotergy in a folding program

Knotergy can supply the loop energies of a program that predicts structures. In that program's
`CMakeLists.txt`:

```cmake
include(FetchContent)
FetchContent_Declare(Knotergy
    GIT_REPOSITORY https://github.com/TheCOBRALab/Knotergy.git
    GIT_TAG        main  # better: the tag of a release, v0.4.0 or later
)
FetchContent_MakeAvailable(Knotergy)
target_link_libraries(MyProgram PRIVATE Knotergy::Knotergy)
```

Only the library is built then, without the executable and the tests. The program loads the
parameters, names the energy models and hands over the sequence. `knotergy::FoldingEnergy`
answers for the models that were selected and for the modified bases of the sequence:

```c++
#include <energy/FoldingEnergy.hpp>

knotergy::AllParams params(vienna_params, rnastructure_params, mod_params, pk_params,
                           knotergy::PKFreeEnergyModel::ViennaRNA2, knotergy::PKEnergyModel::DP09);
knotergy::FoldingEnergy energy(sequence, params);
if (energy.can_pair(i, j)) e = energy.hairpin(i, j);  // positions are 0-based
```

`src/energy/FoldingEnergy.hpp` describes its functions.

Two limits for sequences with modified bases and ViennaRNA's parameters: `can_pair()` goes by the
unmodified base, not by the `pairing_partners` in the JSON files, and folding can take several times
longer than for an unmodified sequence.


## Benchmark data

Because of their size, the datasets used to benchmark Knotergy are not stored in the repository. They are
available as a separate download from the
[benchmark-data-v1 release](https://github.com/TheCOBRALab/Knotergy/releases/tag/benchmark-data-v1).

Download from the command line:

```bash
curl -L -O https://github.com/TheCOBRALab/Knotergy/releases/download/benchmark-data-v1/benchmark_files.zip
unzip benchmark_files.zip
```

The archive contains:

- `ENTRNA_files/`: ENTRNA pseudoknot-free and pseudoknotted sequence–structure sets
- `RNAfold_results/`, `ipknot_results/`: predicted structures for 3,600 sequences (36 lengths × 100)
- `modified_sequences/`, `PK_modified_sequences/`: the same sequences with modified bases (marked `6`)