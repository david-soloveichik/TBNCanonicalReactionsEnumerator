# TBN Canonical Reactions Enumerator

This repository contains tools for analyzing Thermodynamic Binding Networks (TBNs) and enumerating canonical reactions between polymers. The workflow combines stable_tbn's polymer basis computation with Normaliz's Hilbert basis calculation to find fundamental reactions that conserve monomers. The entropy-loss novelty ratio is then evaluated for all these reactions.

## Quick Start

```bash
python coordinate_tbn_normaliz.py tbn.txt --on-target-file tbn_on-target.txt
```

This command automates the entire analysis pipeline from TBN definition to reaction enumeration.

## Overview

The analysis pipeline identifies all minimal "canonical reactions" in a TBN system that:
- Conserve the total count of each monomer type
- Reduce the count of on-target polymers
- May increase the count of off-target polymers

These reactions form the Hilbert basis of a polyhedral cone defined by linear constraints, representing the fundamental ways polymers can interconvert while preserving monomer counts.

## Workflow Details

The individual tools below are provided for advanced users who need fine-grained control.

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

**Output**: Polymer basis showing all stable polymers (locally stable aka unsplittable)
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

### 3. Complete Workflow Coordination
**Tool**: `coordinate_tbn_normaliz.py`

Automates the entire pipeline:
1. Runs stable_tbn to extract polymer basis
2. Parses on-target polymers from file
3. Converts polymers to matrix format
4. Reorders matrix to place on-target polymers first
5. Runs Normaliz to compute reaction Hilbert basis
6. Computes entropy loss and novelty metrics
7. Generates helpful mapping files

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

**Note**: The matrix file is automatically preserved for verification:
```bash
python coordinate_tbn_normaliz.py tbn.txt --on-target-file targets.txt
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

4. Update paths in scripts if needed:
   - Edit the path constants at the top of the Python files:
     - `coordinate_tbn_normaliz.py`: Set `DEFAULT_STABLE_TBN_PATH` and `DEFAULT_NORMALIZ_PATH`
     - `run_stable_tbn_polymer_basis.py`: Set `DEFAULT_STABLE_TBN_PATH`
     - `polymer_to_normaliz.py`: Set `DEFAULT_NORMALIZ_PATH`
   - Alternatively, use command-line options (`--stable-tbn-path` and `--normaliz-path`)

## Example Usage

```bash
# Complete analysis
python coordinate_tbn_normaliz.py examples/tbn.txt --on-target-file targets.txt

# Save to specific directory
python coordinate_tbn_normaliz.py examples/tbn.txt --on-target-file targets.txt --output-dir results/

# Individual steps for advanced users
python run_stable_tbn_polymer_basis.py examples/tbn.txt polymer_basis.txt
python polymer_to_normaliz.py matrix.txt 3 normaliz.in --run-normaliz
python verify_hilbert_basis.py matrix.txt 3 hilbert_basis.txt
```

### On-target file format
Polymer definitions in stable_tbn format, one per line:
```
{A, B, [a1* a2* b1* b2*]}
{[a1 a2 b1 b2 c1], [a2* b1* b2* c1*]}
```

## Output Files

The coordinate script automatically generates and preserves all intermediate files:

- `*_polymer_basis.txt`: Polymer configurations from stable_tbn
- `*_polymer_matrix.txt`: Matrix representation (rows=polymers, cols=monomers)
- `*_polymer_names.txt`: Mapping of polymer indices to descriptions
- `*_normaliz.in`: Normaliz input file with linear system
- `*_hilbert_basis.txt`: Fundamental reactions as Hilbert basis vectors
- `*_entropyloss_novelty.txt`: Entropy loss and novelty analysis for each reaction

### Entropy Loss and Novelty Metrics

The analysis computes two key metrics for each reaction:

- **Entropy Loss (e)**: Number of reactants minus number of products (with multiplicities)
  - Measures how much the reaction reduces the overall count of polymers (units of entropy lost)
  - Higher values indicate more "consolidating" reactions, which are more thermodynamically unfavorable

- **Novelty (l)**: Number of off-target polymers produced (with multiplicities)  
  - Measures how much the reaction creates undesired/off-target products
  - Higher values indicate reactions that produce more unwanted polymers


## License

This project is licensed under the MIT License - see LICENSE file for details.

## Citation

If you use this software in your research, please cite:

- Hamidreza Akef, Minki Hhan, David Soloveichik, "Computing and Bounding Equilibrium Concentrations in Athermic Chemical Systems". In 31st International Conference on DNA Computing and Molecular Programming (DNA 31), 2025.
- David Haley, David Doty, "Computing Properties of Thermodynamic Binding Networks: An Integer Programming Approach". https://arxiv.org/abs/2011.10677
- The Normaliz team, "Normaliz: a tool for computations in affine monoids, vector configurations, lattice polytopes, and rational cones". https://www.normaliz.uni-osnabrueck.de/

## Contributing

Contributions are welcome! Please feel free to submit issues or pull requests.