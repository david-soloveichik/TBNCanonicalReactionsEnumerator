#!/usr/bin/env python3
"""
Extract polymer basis (Hilbert basis) from stable_tbn output.

This script runs stable_tbn with the HILBERT_BASIS formulation and extracts
the resulting polymer basis to a clean text file.

Usage:
    python run_stable_tbn_polymer_basis.py <input_file> [output_file]

Example:
    python run_stable_tbn_polymer_basis.py tbn.txt
    python run_stable_tbn_polymer_basis.py tbn.txt polymer_basis.txt
"""

import argparse
import subprocess
import sys
import os

# Path configuration - Modify this path to match your system
DEFAULT_STABLE_TBN_PATH = '/Users/dsolov/Documents/ResearchTools/stable_tbn/stable_tbn.py'


def run_stable_tbn(input_file, stable_tbn_path=DEFAULT_STABLE_TBN_PATH):
    """
    Run stable_tbn with HILBERT_BASIS formulation.
    
    Args:
        input_file: Path to TBN input file
        stable_tbn_path: Path to stable_tbn.py script
        
    Returns:
        tuple (success, output_text)
    """
    # Check if we need to use python3 explicitly
    python_cmd = 'python3'
    
    # Construct the command
    cmd = [python_cmd, stable_tbn_path, input_file, '--formulation', 'HILBERT_BASIS']
    
    try:
        print(f"Running stable_tbn on {input_file}...")
        result = subprocess.run(cmd, capture_output=True, text=True)
        
        if result.returncode != 0:
            print(f"Error running stable_tbn:")
            print(result.stderr)
            return False, None
            
        # stable_tbn outputs to stdout
        return True, result.stdout
        
    except FileNotFoundError:
        print(f"Error: Could not find stable_tbn.py at '{stable_tbn_path}'")
        print(f"Please specify the correct path using --stable-tbn-path")
        return False, None
    except Exception as e:
        print(f"Error running stable_tbn: {e}")
        return False, None


def extract_polymer_basis(output_text):
    """
    Extract polymer basis from stable_tbn output.
    
    The polymer basis appears in the output between:
    "Found Polymer basis:" and a line of dashes
    
    Args:
        output_text: Full output from stable_tbn
        
    Returns:
        list of polymer strings (e.g., ["{[a b*], [b]}", "{[a]}"])
    """
    polymer_basis = []
    
    # Split output into lines
    lines = output_text.split('\n')
    
    # Find all occurrences of polymer basis sections
    # We'll take the last one as it's likely the final result
    basis_sections = []
    current_section = []
    in_basis_section = False
    
    for line in lines:
        line = line.strip()
        
        if "Found Polymer basis:" in line:
            # Start new section
            if current_section:
                basis_sections.append(current_section)
            current_section = []
            in_basis_section = True
            continue
        elif in_basis_section and line.startswith('---'):
            # Could be start or end dashes
            # If we haven't collected anything yet, these are the start dashes
            if len(current_section) == 0:
                continue
            else:
                # End of polymer basis section (the closing dashes)
                if current_section:
                    basis_sections.append(current_section)
                current_section = []
                in_basis_section = False
                continue
        elif in_basis_section and line and not line.startswith('='):
            # This is content within the polymer basis section
            # It should start with { for polymer definitions
            current_section.append(line)
    
    # Use the last polymer basis section found
    if basis_sections:
        polymer_basis = basis_sections[-1]
    
    return polymer_basis


def save_polymer_basis(polymer_basis, output_file):
    """
    Save polymer basis to a text file.
    
    Args:
        polymer_basis: List of polymer strings
        output_file: Path to output file
    """
    with open(output_file, 'w') as f:
        f.write("# Polymer basis (Hilbert basis from stable_tbn)\n")
        f.write(f"# Number of basis elements: {len(polymer_basis)}\n")
        f.write("#\n")
        
        for polymer in polymer_basis:
            f.write(polymer + "\n")
    
    print(f"Saved {len(polymer_basis)} polymer basis elements to {output_file}")


def main():
    parser = argparse.ArgumentParser(
        description="Extract polymer basis (Hilbert basis) from stable_tbn output",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  # Run on TBN file and save polymer basis:
  python run_stable_tbn_polymer_basis.py tbn.txt
  
  # Specify custom output file:
  python run_stable_tbn_polymer_basis.py tbn.txt my_polymer_basis.txt
  
  # Specify path to stable_tbn:
  python run_stable_tbn_polymer_basis.py tbn.txt --stable-tbn-path /path/to/stable_tbn.py
        """
    )
    
    parser.add_argument('input_file', help='Input TBN file')
    parser.add_argument('output_file', nargs='?', 
                       help='Output file for polymer basis (default: <input>_polymer_basis.txt)')
    parser.add_argument('--stable-tbn-path', 
                       default=DEFAULT_STABLE_TBN_PATH,
                       help='Path to stable_tbn.py script')
    
    args = parser.parse_args()
    
    # Check input file exists
    if not os.path.exists(args.input_file):
        print(f"Error: Input file '{args.input_file}' not found")
        sys.exit(1)
    
    # Determine output file
    if args.output_file:
        output_file = args.output_file
    else:
        # Generate output filename based on input
        base_name = os.path.splitext(args.input_file)[0]
        output_file = base_name + '_polymer_basis.txt'
    
    # Run stable_tbn
    success, output = run_stable_tbn(args.input_file, args.stable_tbn_path)
    
    if not success:
        sys.exit(1)
    
    # Extract polymer basis
    print("Extracting polymer basis from output...")
    polymer_basis = extract_polymer_basis(output)
    
    if not polymer_basis:
        print("Warning: No polymer basis found in output")
        print("Make sure the input file is valid and stable_tbn supports HILBERT_BASIS formulation")
        sys.exit(1)
    
    # Save polymer basis
    save_polymer_basis(polymer_basis, output_file)
    
    # Print summary
    print(f"\nPolymer basis elements found:")
    for polymer in polymer_basis:
        print(f"  {polymer}")


if __name__ == "__main__":
    main()