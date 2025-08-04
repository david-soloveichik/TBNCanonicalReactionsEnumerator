# TBN Canonical Reactions Enumerator

This repository contains tools for analyzing Thermodynamic Binding Networks (TBNs) and enumerating canonical reactions between polymers. The workflow combines stable_tbn's polymer basis computation with Normaliz's Hilbert basis calculation to find fundamental reactions that conserve monomers.

## Quick Start - Main Tool

**The main script is `coordinate_tbn_normaliz.py`** - it automates the entire analysis pipeline from TBN definition to reaction enumeration:

```bash
python coordinate_tbn_normaliz.py tbn.txt --on-target-file tbn_on-target.txt
```

This single command:
1. Extracts polymer basis using stable_tbn
2. Converts polymers to matrix format  
3. Computes canonical reactions using Normaliz
4. Computes entropy loss and novelty metrics for each reaction
5. Generates all output files with helpful mappings

For most users, this is the only command you need to run.

## Overview

The analysis pipeline identifies all minimal "canonical reactions" in a TBN system that:
- Conserve the total count of each monomer type
- Reduce the count of on-target polymers
- May increase the count of off-target polymers

These reactions form the Hilbert basis of a polyhedral cone defined by linear constraints, representing the fundamental ways polymers can interconvert while preserving monomer counts.

## Workflow Details

The following sections describe the individual workflow steps. **Most users should use the main `coordinate_tbn_normaliz.py` script** which automates all these steps. The individual tools are provided for advanced users who need fine-grained control.

### 1. TBN Definition → Polymer Basis
**Tool**: `run_stable_tbn_polymer_basis.py`

Takes a TBN specification file and extracts the polymer basis (Hilbert basis) using stable_tbn:

```bash
python run_stable_tbn_polymer_basis.py tbn.txt
```

**Input**: TBN file with monomer definitions
```
a1 a2 >A
b1 b2 >B
a1* a2* b1* b2*
c1 c2 >C
```

**Output**: Polymer basis showing all stable polymer configurations
```
{A}
{B}
{C}
{A, B, [a1* a2* b1* b2*]}
{[a1 a2 b1 b2 c1], [a2* b1* b2* c1*]}
...
```

### 2. Polymer Basis → Reaction Enumeration
**Tool**: `polymer_to_normaliz.py`

Converts polymer composition data to a linear system and computes the Hilbert basis of reactions:

```bash
python polymer_to_normaliz.py polymer_matrix.txt 3 normaliz.in --run-normaliz
```

**Note**: The number `3` represents how many polymers in the matrix are considered "on-target" (starting from the first row). The coordinate script automatically determines this count based on matches found in the on-target file.

**Input**: Matrix where each row is a polymer and columns are monomer counts
**Output**: Hilbert basis vectors representing fundamental reactions

### 3. Complete Workflow Coordination (MAIN TOOL)
**Tool**: `coordinate_tbn_normaliz.py`

**This is the main script that most users should use.** It automates the entire pipeline from TBN definition to reaction enumeration:

```bash
python coordinate_tbn_normaliz.py tbn.txt --on-target-file targets.txt
```

This script:
1. Runs stable_tbn to extract polymer basis
2. Parses on-target polymers from file in stable_tbn format
3. Converts polymers to matrix format (columns = TBN monomers in order)
4. Reorders matrix to place on-target polymers first
5. Runs Normaliz to compute reaction Hilbert basis
6. Computes entropy loss and novelty metrics for each reaction
7. Generates helpful mapping files for interpretation

## Mathematical Background

### Polymer Conservation System

Given n polymers with m monomer types:
- **Matrix A** (m×n): A[i,j] = count of monomer i in polymer j
- **Vector x** (n×1): x[j] = change in count of polymer j
- **Conservation**: A*x = 0 (total monomer counts unchanged)
- **On-target constraint**: S*x ≤ 0 (on-target polymers don't increase)
- **Off-target constraint**: S'*x ≥ 0 (off-target polymers don't decrease)

The Hilbert basis consists of all minimal non-negative integer solutions to this system.

### Interpreting Results

Each Hilbert basis element is a reaction vector where:
- **Negative values**: polymers consumed in the reaction
- **Positive values**: polymers produced in the reaction
- **Conservation**: total monomer counts remain unchanged

Example reaction vector: `[-1, 0, 0, 1, -1, 0, 1]`
- Consume 1 unit of polymer 1
- Produce 1 unit of polymer 4
- Consume 1 unit of polymer 5
- Produce 1 unit of polymer 7

## Utilities

### `verify_hilbert_basis.py`
Verifies that computed Hilbert basis elements satisfy all constraints:
```bash
python verify_hilbert_basis.py polymer_matrix.txt 3 hilbert_basis.txt
```

### `verify_conservation_of_mass.py`
Verifies that all computed reactions conserve mass by checking monomer balance:
```bash
python verify_conservation_of_mass.py hilbert_basis.txt --matrix-file polymer_matrix.txt
```

**Note**: The matrix file is normally removed during cleanup. Use `--keep-intermediate` when running the coordinate script to preserve it:
```bash
python coordinate_tbn_normaliz.py tbn.txt --on-target-file targets.txt --keep-intermediate
python verify_conservation_of_mass.py tbn_hilbert_basis.txt --matrix-file tbn_polymer_matrix.txt
```

## Requirements

- Python 3.6+
- NumPy
- [stable_tbn](https://github.com/DNA-and-Natural-Algorithms-Group/stablebin) (for polymer basis extraction)
- [Normaliz](https://github.com/Normaliz/Normaliz) (for Hilbert basis computation)

## Installation

1. Install Python dependencies:
   ```bash
   pip install numpy
   ```

2. Install stable_tbn following its documentation

3. Install Normaliz:
   ```bash
   # macOS with Homebrew
   brew install normaliz
   
   # Ubuntu/Debian
   sudo apt install normaliz
   ```

4. Update paths in scripts if needed (see `--stable-tbn-path` and `--normaliz-path` options)

## Example Usage

### Basic workflow
```bash
# Complete analysis with on-target polymers from file
python coordinate_tbn_normaliz.py examples/tbn.txt --on-target-file targets.txt

# Save results to specific directory
python coordinate_tbn_normaliz.py examples/tbn.txt --on-target-file targets.txt --output-dir results/

# Keep intermediate files for debugging
python coordinate_tbn_normaliz.py examples/tbn.txt --on-target-file targets.txt --keep-intermediate
```

### On-target file format
The on-target polymers file should contain polymer definitions in stable_tbn format, one per line:
```
{A, B, [a1* a2* b1* b2*]}
{[a1 a2 b1 b2 c1], [a2* b1* b2* c1*]}
```

The order of monomers within each polymer doesn't matter - `{A, B, [sites]}` is equivalent to `{B, [sites], A}`.

### Individual steps
```bash
# Extract polymer basis only
python run_stable_tbn_polymer_basis.py examples/tbn.txt polymer_basis.txt

# Compute reactions from existing matrix
python polymer_to_normaliz.py matrix.txt 3 normaliz.in --run-normaliz

# Verify Hilbert basis correctness
python verify_hilbert_basis.py matrix.txt 3 hilbert_basis.txt
```

## Output Files

- `*_polymer_basis.txt`: Polymer configurations from stable_tbn
- `*_polymer_matrix.txt`: Matrix representation (rows=polymers, cols=monomers)
- `*_polymer_names.txt`: Mapping of polymer indices to descriptions
- `*_normaliz.in`: Normaliz input file with linear system
- `*_hilbert_basis.txt`: Fundamental reactions as Hilbert basis vectors
- `*_entropyloss_novelty.txt`: Entropy loss and novelty analysis for each reaction

### Entropy Loss and Novelty Metrics

The analysis computes two key metrics for each reaction:

- **Entropy Loss (e)**: Number of reactants minus number of products (with multiplicities)
  - Measures how much the reaction reduces the number of polymer molecules
  - Higher values indicate more "consolidating" reactions

- **Novelty (l)**: Number of off-target polymers produced (with multiplicities)  
  - Measures how much the reaction creates undesired/off-target products
  - Higher values indicate reactions that produce more unwanted polymers

These metrics help identify reactions with different characteristics:
- Low entropy loss, low novelty: Conservative reactions with minimal side effects
- High entropy loss, low novelty: Efficient consolidation with few unwanted products
- Low entropy loss, high novelty: Reactions that mainly produce off-target polymers
- High entropy loss, high novelty: Complex reactions with many products

## License

This project is licensed under the MIT License - see LICENSE file for details.

## Citation

If you use this software in your research, please cite:

- David Haley, David Doty, "Computing Properties of Thermodynamic Binding Networks: An Integer Programming Approach". https://arxiv.org/abs/2011.10677
- The Normaliz team, "Normaliz: a tool for computations in affine monoids, vector configurations, lattice polytopes, and rational cones". https://www.normaliz.uni-osnabrueck.de/

## Contributing

Contributions are welcome! Please feel free to submit issues or pull requests.