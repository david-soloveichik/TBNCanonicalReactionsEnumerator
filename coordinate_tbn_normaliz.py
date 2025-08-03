#!/usr/bin/env python3
"""
Coordinate stable_tbn polymer basis extraction and Normaliz Hilbert basis computation.

This script provides an end-to-end workflow:
1. Takes a TBN input file (stable_tbn format)
2. Runs stable_tbn to extract the polymer basis (Hilbert basis)
3. Converts the polymer basis to matrix format
4. Runs polymer_to_normaliz to compute the Hilbert basis of reactions

The conversion step transforms polymer representations like:
    {A, B, [a1* a2* b1* b2*]}
Into matrix rows representing monomer counts in each polymer.

Usage:
    python coordinate_tbn_normaliz.py tbn.txt --num-on-target 3
    python coordinate_tbn_normaliz.py tbn.txt --num-on-target 5 --output-dir results/

Author: Assistant
Date: 2025
"""

import argparse
import os
import sys
import subprocess
import tempfile
import shutil
import re
from collections import defaultdict, OrderedDict


def parse_polymer_basis_file(filepath):
    """
    Parse polymer basis file to extract polymer definitions.
    
    Returns:
        list of polymer strings (e.g., ["{A}", "{B, [a1* a2*]}"])
    """
    polymers = []
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            # Skip comments and empty lines
            if not line or line.startswith('#'):
                continue
            # Each non-comment line should be a polymer definition
            polymers.append(line)
    
    return polymers


def parse_polymer_string(polymer_str):
    """
    Parse a polymer string to extract named monomers and binding site complexes.
    
    Args:
        polymer_str: String like "{A, B, [a1* a2* b1* b2*]}"
        
    Returns:
        tuple (named_monomers, binding_complexes)
        where named_monomers is a list of monomer names (e.g., ["A", "B"])
        and binding_complexes is a list of binding site lists
    """
    # Remove outer braces
    content = polymer_str.strip()
    if content.startswith('{') and content.endswith('}'):
        content = content[1:-1].strip()
    
    named_monomers = []
    binding_complexes = []
    
    # Split by commas, but need to handle nested brackets
    parts = []
    current_part = ""
    bracket_depth = 0
    
    for char in content:
        if char == '[':
            bracket_depth += 1
        elif char == ']':
            bracket_depth -= 1
        elif char == ',' and bracket_depth == 0:
            parts.append(current_part.strip())
            current_part = ""
            continue
        current_part += char
    
    if current_part.strip():
        parts.append(current_part.strip())
    
    # Process each part
    for part in parts:
        part = part.strip()
        if part.startswith('[') and part.endswith(']'):
            # This is a binding complex
            sites = part[1:-1].strip().split()
            binding_complexes.append(sites)
        else:
            # This is a named monomer
            named_monomers.append(part)
    
    return named_monomers, binding_complexes


def read_tbn_file(filepath):
    """
    Read TBN file to extract ALL monomer definitions in order.
    
    Returns:
        list of tuples (index, name_or_none, binding_sites)
    """
    monomers = []
    
    with open(filepath, 'r') as f:
        for line_idx, line in enumerate(f):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            # Parse line - could have quantity prefix and name suffix
            parts = line.split()
            if not parts:
                continue
            
            # Check for quantity prefix (e.g., "2[...]" or "inf[...]")
            if '[' in parts[0]:
                # Complex format, skip for now as we just need the definitions
                continue
            
            # Look for name suffix (e.g., ">A")
            name = None
            binding_sites = []
            
            for i, part in enumerate(parts):
                if part.startswith('>'):
                    name = part[1:]
                    binding_sites = parts[:i]
                    break
            else:
                # No name found, this is an unnamed monomer
                binding_sites = parts
            
            # Store monomer with its original index
            monomers.append((len(monomers), name, binding_sites))
    
    return monomers


def build_tbn_monomer_counts(polymers, tbn_monomers):
    """
    Convert polymer basis to matrix format using TBN monomer order.
    
    Columns correspond to monomers in the order they appear in the TBN file.
    
    Args:
        polymers: List of polymer strings from polymer basis
        tbn_monomers: List of tuples (index, name_or_none, binding_sites) from TBN file
        
    Returns:
        tuple (matrix, polymer_names, monomer_descriptions)
        where matrix[i][j] is count of TBN monomer j in polymer i
    """
    # Create descriptions for each monomer
    monomer_descriptions = []
    for idx, name, sites in tbn_monomers:
        if name:
            desc = f"{name} ({' '.join(sites)})"
        else:
            desc = ' '.join(sites)
        monomer_descriptions.append(desc)
    
    print(f"TBN file contains {len(tbn_monomers)} monomers:")
    for i, desc in enumerate(monomer_descriptions):
        print(f"  Column {i+1}: {desc}")
    
    # Build matrix
    matrix = []
    polymer_names = []
    unmatched_entities = set()
    
    for polymer_str in polymers:
        named_monomers, binding_complexes = parse_polymer_string(polymer_str)
        
        # Initialize counts for this polymer
        monomer_counts = [0] * len(tbn_monomers)
        
        # Count named monomers
        for monomer_name in named_monomers:
            matched = False
            for idx, name, sites in tbn_monomers:
                if name == monomer_name:
                    monomer_counts[idx] += 1
                    matched = True
                    break
            if not matched:
                unmatched_entities.add(f"Named monomer: {monomer_name}")
        
        # Count binding complexes
        for complex_sites in binding_complexes:
            matched = False
            # Try to match with TBN monomers by comparing binding sites
            for idx, name, sites in tbn_monomers:
                if set(complex_sites) == set(sites):
                    monomer_counts[idx] += 1
                    matched = True
                    break
            if not matched:
                unmatched_entities.add(f"Complex: [{' '.join(complex_sites)}]")
        
        matrix.append(monomer_counts)
        polymer_names.append(polymer_str)
    
    if unmatched_entities:
        print("\nWarning: Could not match the following entities to TBN monomers:")
        for entity in sorted(unmatched_entities):
            print(f"  - {entity}")
    
    return matrix, polymer_names, monomer_descriptions


def build_species_counts(polymers):
    """
    Convert polymer basis to matrix format treating each unique entity as a species.
    
    Each unique named monomer or binding complex becomes a column in the matrix.
    
    Args:
        polymers: List of polymer strings from polymer basis
        
    Returns:
        tuple (matrix, polymer_names, species_names)
        where matrix[i][j] is count of species j in polymer i
    """
    # First pass: collect all unique species (monomers and complexes)
    all_species = OrderedDict()  # Use OrderedDict to maintain consistent ordering
    
    for polymer_str in polymers:
        named_monomers, binding_complexes = parse_polymer_string(polymer_str)
        
        # Add named monomers
        for monomer in named_monomers:
            if monomer not in all_species:
                all_species[monomer] = 'monomer'
        
        # Add binding complexes (convert to string for use as key)
        for complex_sites in binding_complexes:
            complex_key = '[' + ' '.join(complex_sites) + ']'
            if complex_key not in all_species:
                all_species[complex_key] = 'complex'
    
    # Get ordered list of species
    species_names = list(all_species.keys())
    print(f"Found {len(species_names)} unique species:")
    for i, species in enumerate(species_names):
        print(f"  {i+1}. {species}")
    
    # Second pass: build count matrix
    matrix = []
    polymer_names = []
    
    for polymer_str in polymers:
        named_monomers, binding_complexes = parse_polymer_string(polymer_str)
        
        # Initialize counts for this polymer
        species_counts = [0] * len(species_names)
        
        # Count named monomers
        for monomer in named_monomers:
            if monomer in species_names:
                idx = species_names.index(monomer)
                species_counts[idx] += 1
        
        # Count binding complexes
        for complex_sites in binding_complexes:
            complex_key = '[' + ' '.join(complex_sites) + ']'
            if complex_key in species_names:
                idx = species_names.index(complex_key)
                species_counts[idx] += 1
        
        matrix.append(species_counts)
        polymer_names.append(polymer_str)
    
    return matrix, polymer_names, species_names


def write_matrix_file(matrix, filepath, column_descriptions=None):
    """
    Write matrix to file in format expected by polymer_to_normaliz.
    
    Each row is a polymer, values are space-separated monomer counts.
    """
    with open(filepath, 'w') as f:
        f.write("# Matrix format for polymer_to_normaliz\n")
        f.write("# Each row is a polymer, each column is a monomer from TBN file\n")
        if column_descriptions:
            f.write("# Column order (from TBN file):\n")
            for i, desc in enumerate(column_descriptions):
                f.write(f"#   Column {i+1}: {desc}\n")
        f.write("#\n")
        
        for row in matrix:
            f.write(" ".join(str(x) for x in row) + "\n")


def run_command(cmd, description):
    """
    Run a command and handle errors.
    
    Args:
        cmd: Command list
        description: Description for error messages
        
    Returns:
        tuple (success, output)
    """
    try:
        print(f"{description}...")
        result = subprocess.run(cmd, capture_output=True, text=True)
        
        if result.returncode != 0:
            print(f"Error during {description}:")
            print(result.stderr)
            return False, None
            
        return True, result.stdout
        
    except Exception as e:
        print(f"Error during {description}: {e}")
        return False, None


def main():
    parser = argparse.ArgumentParser(
        description="Coordinate stable_tbn polymer basis extraction and Normaliz computation",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  # Basic usage with 3 on-target polymers:
  python coordinate_tbn_normaliz.py tbn.txt --num-on-target 3
  
  # Specify output directory:
  python coordinate_tbn_normaliz.py tbn.txt --num-on-target 5 --output-dir results/
  
  # Keep intermediate files for debugging:
  python coordinate_tbn_normaliz.py tbn.txt --num-on-target 3 --keep-intermediate
        """
    )
    
    parser.add_argument('input_file', help='Input TBN file')
    parser.add_argument('--num-on-target', type=int, required=True,
                       help='Number of on-target polymers for Normaliz')
    parser.add_argument('--output-dir', default='.',
                       help='Output directory (default: current directory)')
    parser.add_argument('--keep-intermediate', action='store_true',
                       help='Keep intermediate files')
    parser.add_argument('--stable-tbn-path',
                       default='/Users/dsolov/Documents/ResearchTools/stable_tbn/stable_tbn.py',
                       help='Path to stable_tbn.py')
    parser.add_argument('--normaliz-path',
                       default='/Users/dsolov/Documents/ResearchTools/Normaliz/normaliz',
                       help='Path to normaliz executable')
    
    args = parser.parse_args()
    
    # Validate input file
    if not os.path.exists(args.input_file):
        print(f"Error: Input file '{args.input_file}' not found")
        sys.exit(1)
    
    # Create output directory if needed
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Determine output file names
    base_name = os.path.splitext(os.path.basename(args.input_file))[0]
    polymer_basis_file = os.path.join(args.output_dir, f"{base_name}_polymer_basis.txt")
    matrix_file = os.path.join(args.output_dir, f"{base_name}_polymer_matrix.txt")
    normaliz_input_file = os.path.join(args.output_dir, f"{base_name}_normaliz.in")
    hilbert_output_file = os.path.join(args.output_dir, f"{base_name}_hilbert_basis.txt")
    
    print(f"Processing TBN file: {args.input_file}")
    print(f"Output directory: {args.output_dir}")
    print()
    
    # Step 1: Read TBN file to get monomer definitions
    print("Step 1: Reading TBN file for monomer definitions...")
    tbn_monomers = read_tbn_file(args.input_file)
    print(f"Found {len(tbn_monomers)} monomers in TBN file")
    
    # Step 2: Run stable_tbn to get polymer basis
    print("\nStep 2: Running stable_tbn to extract polymer basis...")
    cmd = [
        'python3',
        'run_stable_tbn_polymer_basis.py',
        args.input_file,
        polymer_basis_file,
        '--stable-tbn-path', args.stable_tbn_path
    ]
    
    success, _ = run_command(cmd, "stable_tbn polymer basis extraction")
    if not success:
        sys.exit(1)
    
    # Step 3: Parse polymer basis
    print("\nStep 3: Parsing polymer basis...")
    polymers = parse_polymer_basis_file(polymer_basis_file)
    print(f"Found {len(polymers)} polymers in basis")
    
    # Step 4: Convert to matrix format
    print("\nStep 4: Converting polymer basis to matrix format...")
    try:
        matrix, polymer_names, monomer_descriptions = build_tbn_monomer_counts(polymers, tbn_monomers)
        print(f"\nCreated {len(matrix)}x{len(monomer_descriptions)} matrix")
        
        # Write matrix file
        write_matrix_file(matrix, matrix_file, monomer_descriptions)
        print(f"Wrote matrix to {matrix_file}")
        
    except Exception as e:
        print(f"Error during conversion: {e}")
        sys.exit(1)
    
    # Create a mapping file for polymer names (optional)
    polymer_names_file = os.path.join(args.output_dir, f"{base_name}_polymer_names.txt")
    with open(polymer_names_file, 'w') as f:
        f.write("# Polymer index to name mapping\n")
        for i, name in enumerate(polymer_names):
            f.write(f"P{i+1}: {name}\n")
    print(f"Saved polymer names mapping to {polymer_names_file}")
    
    # Step 5: Run polymer_to_normaliz
    print("\nStep 5: Running polymer_to_normaliz...")
    cmd = [
        'python3',
        'polymer_to_normaliz.py',
        matrix_file,
        str(args.num_on_target),
        normaliz_input_file,
        '--run-normaliz',
        '--normaliz-path', args.normaliz_path,
        '--hilbert-output', hilbert_output_file
    ]
    
    success, _ = run_command(cmd, "Normaliz Hilbert basis computation")
    if not success:
        sys.exit(1)
    
    # Clean up intermediate files if requested
    if not args.keep_intermediate:
        print("\nCleaning up intermediate files...")
        try:
            if os.path.exists(matrix_file):
                os.remove(matrix_file)
            # Keep polymer_basis_file as it might be useful
        except Exception as e:
            print(f"Warning: Could not remove intermediate files: {e}")
    
    print("\nComplete! Results saved to:")
    print(f"  - Polymer basis: {polymer_basis_file}")
    print(f"  - Polymer names mapping: {polymer_names_file}")
    print(f"  - Normaliz input: {normaliz_input_file}")
    print(f"  - Hilbert basis: {hilbert_output_file}")
    print("\nTo interpret the Hilbert basis:")
    print("  - Each row is a reaction vector")
    print("  - Negative values indicate consumed polymers")
    print("  - Positive values indicate produced polymers")
    print(f"  - See {polymer_names_file} for polymer index mapping")


if __name__ == "__main__":
    main()