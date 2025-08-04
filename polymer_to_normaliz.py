#!/usr/bin/env python3
"""
Convert polymer data to Normaliz input format for Hilbert basis computation.

This script is used in the analysis of monomer-polymer systems by:
1. Reading polymer composition data (monomer counts per polymer)
2. Constructing a linear system that models monomer conservation
3. Generating input for Normaliz (a tool for discrete convex geometry)
4. Optionally running Normaliz and extracting the Hilbert basis

BACKGROUND:
-----------
In polymer chemistry, monomers combine to form polymers. This script helps find
all minimal "reactions" that:
- Conserve the total count of each monomer type
- Reduce the count of on-target polymers
- Maintain or increase the count of off-target polymers (cannot decrease)

These reactions form the Hilbert basis of a polyhedral cone defined by linear
constraints.

INPUT FORMAT:
-------------
The input file should contain polymer data where:
- Each line represents one polymer
- Each value in a line is the count of a specific monomer type
- Values can be space, comma, or tab delimited
- Lines starting with '#' are treated as comments
- All polymers must have the same number of monomer types

The first 's' polymers in the file are designated as "on-target" polymers
(those we want to reduce), while the remaining are "off-target" polymers.

MATHEMATICAL MODEL:
-------------------
Given n polymers with m monomer types:
- Matrix A (m×n): A[i,j] = count of monomer i in polymer j
- Vector x (n×1): x[j] = change in count of polymer j
- Conservation constraint: A*x = 0 (total monomer counts unchanged)
- On-target constraint: S*x ≤ 0 (on-target polymers don't increase)
  where S selects the first s polymers
- Off-target constraint: S'*x ≥ 0 (off-target polymers don't decrease)
  where S' selects the remaining (n-s) polymers

The Hilbert basis consists of all minimal non-negative integer solutions
to this system, representing fundamental reactions.

OUTPUT:
-------
1. Normaliz input file (.in) containing the linear system
2. Optionally: Normaliz output file (.out) with full results
3. Optionally: Extracted Hilbert basis file (.txt) with basis vectors

Each Hilbert basis element is a vector where:
- Negative values indicate polymers that are consumed
- Positive values indicate polymers that are produced
- The sum preserves total monomer counts

REQUIREMENTS:
-------------
- Python 3 with numpy
- Normaliz (optional, for automatic computation)
  Download from: https://github.com/Normaliz/Normaliz

EXAMPLE USAGE:
--------------
# Just create Normaliz input:
python polymer_to_normaliz.py polymers.txt 5 system.in

# Run Normaliz and extract results:
python polymer_to_normaliz.py polymers.txt 5 system.in --run-normaliz

# With custom Normaliz path:
python polymer_to_normaliz.py polymers.txt 5 system.in --run-normaliz \\
    --normaliz-path /path/to/normaliz --hilbert-output reactions.txt
"""

import argparse
import numpy as np
import sys
import re
import subprocess
import os

# Default Normaliz executable path
# Change this if Normaliz is installed in a different location
DEFAULT_NORMALIZ_PATH = '/Users/dsolov/Documents/ResearchTools/Normaliz/normaliz'


def parse_polymer_file(filename):
    """
    Read polymer data from file.
    
    Each line should contain space/comma/tab delimited non-negative integers
    representing monomer counts for that polymer.
    
    Returns:
        numpy array of shape (n_polymers, n_monomers)
    """
    polymers = []
    
    with open(filename, 'r') as f:
        for line_num, line in enumerate(f, 1):
            # Skip empty lines and comments
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            # Split by space, comma, or tab
            values = re.split(r'[\s,\t]+', line)
            
            try:
                # Convert to integers and validate non-negativity
                polymer = [int(v) for v in values if v]
                if any(v < 0 for v in polymer):
                    raise ValueError(f"Line {line_num}: Negative values not allowed")
                
                polymers.append(polymer)
            except ValueError as e:
                print(f"Error parsing line {line_num}: {line}")
                print(f"  {e}")
                sys.exit(1)
    
    if not polymers:
        print("Error: No polymer data found in file")
        sys.exit(1)
    
    # Convert to numpy array and validate dimensions
    polymers_array = np.array(polymers)
    
    # Check that all polymers have the same number of monomers
    if len(set(len(p) for p in polymers)) > 1:
        print("Error: All polymers must have the same number of monomer types")
        sys.exit(1)
    
    return polymers_array


def construct_matrices(polymers, num_on_target):
    """
    Construct matrices A, S, and S_prime for the linear system.
    
    Args:
        polymers: numpy array of shape (n_polymers, n_monomers)
        num_on_target: number of on-target polymers (first s polymers)
    
    Returns:
        A: matrix such that A*x gives monomer counts from polymer counts
        S: matrix that selects on-target polymers
        S_prime: matrix that selects off-target polymers
    """
    n_polymers, _ = polymers.shape
    
    if num_on_target > n_polymers:
        print(f"Error: Number of on-target polymers ({num_on_target}) exceeds total polymers ({n_polymers})")
        sys.exit(1)
    
    # A matrix: transpose of polymer matrix
    # If x is polymer counts, A*x gives monomer counts
    A = polymers.T
    
    # S matrix: selects first num_on_target polymers
    # S has num_on_target rows and n_polymers columns
    S = np.zeros((num_on_target, n_polymers), dtype=int)
    for i in range(num_on_target):
        S[i, i] = 1
    
    # S_prime matrix: selects off-target polymers (from num_on_target to n_polymers-1)
    # S_prime has (n_polymers - num_on_target) rows and n_polymers columns
    n_off_target = n_polymers - num_on_target
    S_prime = np.zeros((n_off_target, n_polymers), dtype=int)
    for i in range(n_off_target):
        S_prime[i, num_on_target + i] = 1
    
    return A, S, S_prime


def write_normaliz_input(A, S, S_prime, output_file):
    """
    Write Normaliz input file for the linear system:
    A*x = 0
    S*x <= 0
    S_prime*x >= 0
    
    Args:
        A: matrix for equality constraints
        S: matrix for on-target inequality constraints
        S_prime: matrix for off-target inequality constraints
        output_file: path to output file
    """
    n_monomers, n_polymers = A.shape
    n_on_target, _ = S.shape
    n_off_target, _ = S_prime.shape
    
    with open(output_file, 'w') as f:
        # Header comment
        f.write("/* Normaliz input for polymer Hilbert basis computation */\n")
        f.write(f"/* {n_polymers} polymers, {n_monomers} monomer types, {n_on_target} on-target, {n_off_target} off-target */\n\n")
        
        # Ambient space dimension (number of polymer variables)
        f.write(f"amb_space {n_polymers}\n\n")
        
        # Equality constraints: A*x = 0
        f.write(f"/* Conservation of monomers: A*x = 0 */\n")
        f.write(f"equations {n_monomers}\n")
        for row in A:
            f.write(" ".join(map(str, row)) + "\n")
        f.write("\n")
        
        # Inequality constraints: S*x <= 0 and S_prime*x >= 0
        # In Normaliz format, we need -S*x >= 0 for S*x <= 0
        # and S_prime*x >= 0 directly
        total_inequalities = n_on_target + n_off_target
        f.write(f"/* On-target constraints: S*x <= 0, Off-target constraints: S_prime*x >= 0 */\n")
        f.write(f"inequalities {total_inequalities}\n")
        
        # On-target constraints: S*x <= 0 becomes -S*x >= 0
        for row in S:
            f.write(" ".join(map(str, -row)) + "\n")
        
        # Off-target constraints: S_prime*x >= 0 (no negation needed)
        for row in S_prime:
            f.write(" ".join(map(str, row)) + "\n")
        f.write("\n")
        
        # Computation goal
        f.write("/* Compute Hilbert basis */\n")
        f.write("HilbertBasis\n")


def run_normaliz(normaliz_input_file, normaliz_path='normaliz'):
    """
    Run Normaliz on the input file.
    
    Args:
        normaliz_input_file: path to Normaliz input file
        normaliz_path: path to Normaliz executable (default: 'normaliz')
        
    Returns:
        tuple (success, output_file_path)
    """
    try:
        # Run Normaliz
        print(f"Running Normaliz...")
        result = subprocess.run([normaliz_path, normaliz_input_file], 
                              capture_output=True, text=True)
        
        if result.returncode != 0:
            print(f"Error running Normaliz:")
            print(result.stderr)
            return False, None
            
        # Normaliz creates output file with .out extension
        output_file = normaliz_input_file.rsplit('.', 1)[0] + '.out'
        
        if not os.path.exists(output_file):
            print(f"Error: Normaliz output file {output_file} not found")
            return False, None
            
        return True, output_file
        
    except FileNotFoundError:
        print(f"Error: Normaliz executable not found at '{normaliz_path}'")
        print(f"Please specify the correct path using --normaliz-path")
        return False, None
    except Exception as e:
        print(f"Error running Normaliz: {e}")
        return False, None


def parse_hilbert_basis(normaliz_output_file):
    """
    Parse Normaliz output file and extract Hilbert basis elements.
    
    Args:
        normaliz_output_file: path to Normaliz .out file
        
    Returns:
        list of Hilbert basis vectors (as lists of integers)
    """
    hilbert_basis = []
    in_hilbert_section = False
    found_header = False
    
    with open(normaliz_output_file, 'r') as f:
        for line in f:
            line = line.strip()
            
            # Look for the Hilbert basis section - multiple possible formats
            if ("lattice points in polytope (Hilbert basis elements of degree 1):" in line or
                "Hilbert basis elements:" in line):
                in_hilbert_section = True
                found_header = True
                continue
            elif "Hilbert basis elements of higher degree:" in line and found_header:
                # This section contains additional basis elements
                continue
            elif in_hilbert_section and ("extreme rays:" in line or 
                                        "support hyperplanes:" in line or
                                        "equations:" in line or
                                        "basis elements of generated" in line or
                                        line.startswith("***")):
                # End of Hilbert basis section
                break
            
            # Parse Hilbert basis vectors
            if in_hilbert_section and line and not line.startswith('*'):
                # Skip empty lines and separator lines
                if line and all(c in '0123456789 -' for c in line):
                    try:
                        vector = [int(x) for x in line.split()]
                        if vector:  # Non-empty vector
                            hilbert_basis.append(vector)
                    except ValueError:
                        pass  # Skip lines that can't be parsed
    
    return hilbert_basis


def save_hilbert_basis(hilbert_basis, output_file, polymer_names=None):
    """
    Save Hilbert basis to a file.
    
    Args:
        hilbert_basis: list of basis vectors
        output_file: path to output file
        polymer_names: optional list of polymer names for header
    """
    with open(output_file, 'w') as f:
        f.write("# Hilbert basis elements\n")
        f.write(f"# Number of elements: {len(hilbert_basis)}\n")
        
        if polymer_names:
            f.write("# Columns: " + " ".join(polymer_names) + "\n")
        else:
            f.write(f"# Each row is a basis vector with {len(hilbert_basis[0]) if hilbert_basis else 0} components\n")
        
        f.write("#\n")
        
        for vector in hilbert_basis:
            f.write(" ".join(f"{v:4d}" for v in vector) + "\n")
    
    print(f"Saved {len(hilbert_basis)} Hilbert basis elements to {output_file}")


def main():
    parser = argparse.ArgumentParser(
        description="Convert polymer data to Normaliz input format and compute Hilbert basis",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  # Just create Normaliz input file:
  python polymer_to_normaliz.py polymers.txt 5 normaliz_input.in
  
  # Run Normaliz and extract Hilbert basis:
  python polymer_to_normaliz.py polymers.txt 5 normaliz_input.in --run-normaliz
  
  # Specify custom Normaliz path and output file:
  python polymer_to_normaliz.py polymers.txt 5 normaliz_input.in \\
    --run-normaliz --normaliz-path /path/to/normaliz \\
    --hilbert-output hilbert_basis.txt
        """
    )
    
    parser.add_argument('input_file', help='Input file with polymer data')
    parser.add_argument('num_on_target', type=int, 
                       help='Number of on-target polymers (first s polymers)')
    parser.add_argument('output_file', help='Output Normaliz input file')
    parser.add_argument('--run-normaliz', action='store_true',
                       help='Run Normaliz after creating input file')
    parser.add_argument('--normaliz-path', default='normaliz',
                       help='Path to Normaliz executable (default: normaliz)')
    parser.add_argument('--hilbert-output', 
                       help='Output file for Hilbert basis (default: auto-generated)')
    
    args = parser.parse_args()
    
    # Read polymer data
    print(f"Reading polymer data from {args.input_file}...")
    polymers = parse_polymer_file(args.input_file)
    n_polymers, n_monomers = polymers.shape
    print(f"Found {n_polymers} polymers with {n_monomers} monomer types each")
    
    # Construct matrices
    print(f"Constructing matrices (first {args.num_on_target} polymers are on-target)...")
    A, S, S_prime = construct_matrices(polymers, args.num_on_target)
    
    # Write Normaliz input
    print(f"Writing Normaliz input to {args.output_file}...")
    write_normaliz_input(A, S, S_prime, args.output_file)
    
    if args.run_normaliz:
        # Try to use provided path first, then fall back to default path
        normaliz_paths = [args.normaliz_path]
        if args.normaliz_path == 'normaliz':
            # Also try the default full path
            normaliz_paths.append(DEFAULT_NORMALIZ_PATH)
        
        success = False
        normaliz_output = None
        
        for path in normaliz_paths:
            success, normaliz_output = run_normaliz(args.output_file, path)
            if success:
                break
        
        if success and normaliz_output:
            # Parse Hilbert basis
            print(f"Parsing Normaliz output...")
            hilbert_basis = parse_hilbert_basis(normaliz_output)
            
            if hilbert_basis:
                # Determine output file for Hilbert basis
                if args.hilbert_output:
                    hilbert_file = args.hilbert_output
                else:
                    # Auto-generate name based on input file
                    base_name = args.output_file.rsplit('.', 1)[0]
                    hilbert_file = base_name + '_hilbert_basis.txt'
                
                # Create polymer names for header
                polymer_names = [f"P{i+1}" for i in range(n_polymers)]
                
                # Save Hilbert basis
                save_hilbert_basis(hilbert_basis, hilbert_file, polymer_names)
                
                # Print summary
                print(f"\nSummary:")
                print(f"  - {len(hilbert_basis)} Hilbert basis elements found")
                print(f"  - Each element is a {n_polymers}-dimensional vector")
                print(f"  - First {args.num_on_target} components correspond to on-target polymers")
                print(f"  - Remaining {n_polymers - args.num_on_target} components correspond to off-target polymers")
            else:
                print("Warning: No Hilbert basis elements found in Normaliz output")
        else:
            print("Failed to run Normaliz")
            sys.exit(1)
    else:
        print("\nDone! You can now run Normaliz with:")
        print(f"  normaliz {args.output_file}")
        print("\nOr re-run this script with --run-normaliz to automatically run Normaliz")


if __name__ == "__main__":
    main()