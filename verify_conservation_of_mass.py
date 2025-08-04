#!/usr/bin/env python3
"""
Verify conservation of mass for TBN canonical reactions.

This script reads the output of coordinate_tbn_normaliz.py and verifies that every 
canonical reaction (Hilbert basis element) conserves mass by ensuring net zero 
change of each monomer type.

BACKGROUND:
-----------
In Thermodynamic Binding Networks (TBNs), canonical reactions represent fundamental
ways polymers can interconvert while conserving monomer counts. This script validates
that the computed Hilbert basis correctly represents mass-conserving reactions.

The TBN coordinate script treats each line in the TBN file as a distinct chemical 
entity (monomer type), creating a polymer composition matrix where each polymer's
monomer content is represented as counts of these entities.

INPUT FILES:
------------
1. Hilbert basis file: Contains reaction vectors (from coordinate_tbn_normaliz.py)
2. Polymer matrix file: Contains polymer-to-monomer composition matrix
3. Polymer names file: Maps polymer indices to chemical structures (optional)

VERIFICATION PROCESS:
---------------------
For each reaction vector x and polymer composition matrix A:
- Calculate net monomer change: A^T * x
- Verify all monomer changes are zero (mass conservation)
- Report any violations with detailed breakdown

USAGE:
------
    python verify_conservation_of_mass.py tbn_hilbert_basis.txt --matrix-file tbn_polymer_matrix.txt

The script automatically looks for the corresponding polymer names file for better output formatting.

IMPORTANT: The matrix file is normally removed by coordinate_tbn_normaliz.py during cleanup.
Use the --keep-intermediate flag when running coordinate_tbn_normaliz.py to preserve the matrix file:
    python coordinate_tbn_normaliz.py tbn.txt --on-target-file targets.txt --keep-intermediate

REQUIREMENTS:
-------------
- Python 3.6+ with NumPy
- Output files from coordinate_tbn_normaliz.py

Author: Claude
Date: 2025
"""

import argparse
import numpy as np
import sys


def parse_hilbert_basis_file(filepath):
    """
    Parse Hilbert basis file to extract reaction vectors.
    
    Args:
        filepath: path to Hilbert basis file
        
    Returns:
        numpy array of shape (n_reactions, n_polymers)
    """
    reactions = []
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            # Skip comments and empty lines
            if not line or line.startswith('#'):
                continue
            
            # Parse reaction vector
            try:
                vector = [int(x) for x in line.split()]
                reactions.append(vector)
            except ValueError:
                print(f"Warning: Could not parse line: {line}")
                continue
    
    if not reactions:
        raise ValueError("No reaction vectors found in Hilbert basis file")
    
    return np.array(reactions)




def verify_mass_conservation(reactions, polymer_matrix, monomers, polymers, verbose=True):
    """
    Verify mass conservation for all reactions.
    
    Args:
        reactions: array of reaction vectors (n_reactions, n_polymers)
        polymer_matrix: monomer composition matrix (n_polymers, n_monomers)
        monomers: list of monomer names
        polymers: list of polymer strings for reporting
        verbose: print detailed output
        
    Returns:
        dict with verification results
    """
    n_reactions = reactions.shape[0]
    results = {
        'n_reactions': n_reactions,
        'n_polymers': len(polymers),
        'n_monomers': len(monomers),
        'all_conserved': True,
        'reaction_results': []
    }
    
    if verbose:
        print("\n" + "="*60)
        print("MASS CONSERVATION VERIFICATION")
        print("="*60)
        print(f"Number of reactions: {n_reactions}")
        print(f"Number of polymers: {len(polymers)}")
        print(f"Number of monomer types: {len(monomers)}")
        print(f"Monomers: {', '.join(monomers)}")
        print("="*60)
    
    for reaction_idx, reaction in enumerate(reactions):
        if verbose:
            print(f"\nReaction {reaction_idx + 1}: {reaction}")
            print("-" * 40)
        
        reaction_result = {
            'index': reaction_idx,
            'reaction': reaction.tolist(),
            'conserved': True,
            'monomer_changes': {},
            'errors': []
        }
        
        # Calculate net monomer change: polymer_matrix.T @ reaction
        # This gives us the change in each monomer type
        monomer_changes = polymer_matrix.T @ reaction
        
        # Check if all monomer changes are zero
        conservation_violated = False
        for monomer_idx, change in enumerate(monomer_changes):
            monomer = monomers[monomer_idx]
            reaction_result['monomer_changes'][monomer] = int(change)
            
            if change != 0:
                conservation_violated = True
                reaction_result['errors'].append(f"Monomer {monomer}: net change = {change}")
        
        if conservation_violated:
            reaction_result['conserved'] = False
            results['all_conserved'] = False
            
            if verbose:
                print("❌ MASS CONSERVATION VIOLATED!")
                for error in reaction_result['errors']:
                    print(f"   {error}")
        else:
            if verbose:
                print("✅ Mass conservation: PASSED")
                print("   All monomer types have zero net change")
        
        # Show reaction interpretation if verbose
        if verbose:
            consumed = []
            produced = []
            for i, val in enumerate(reaction):
                if val < 0:
                    # Extract just the polymer name part (remove "P1: " prefix)
                    polymer_name = polymers[i]
                    if polymer_name.startswith(f"P{i+1}: "):
                        display_name = polymer_name[len(f"P{i+1}: "):]
                    else:
                        display_name = polymer_name
                    consumed.append(f"{display_name}: {-val}")
                elif val > 0:
                    # Extract just the polymer name part (remove "P1: " prefix)
                    polymer_name = polymers[i]
                    if polymer_name.startswith(f"P{i+1}: "):
                        display_name = polymer_name[len(f"P{i+1}: "):]
                    else:
                        display_name = polymer_name
                    produced.append(f"{display_name}: {val}")
            
            if consumed:
                print(f"   Consumes: {', '.join(consumed)}")
            if produced:
                print(f"   Produces: {', '.join(produced)}")
            
            # Show monomer balance
            print("   Monomer balance:")
            for monomer, change in reaction_result['monomer_changes'].items():
                status = "✓" if change == 0 else "✗"
                print(f"     {status} {monomer}: {change:+d}")
        
        results['reaction_results'].append(reaction_result)
    
    # Summary
    if verbose:
        print("\n" + "="*60)
        print("SUMMARY")
        print("="*60)
        conserved_count = sum(1 for r in results['reaction_results'] if r['conserved'])
        print(f"Mass-conserved reactions: {conserved_count}/{n_reactions}")
        
        if results['all_conserved']:
            print("\n🎉 ALL REACTIONS CONSERVE MASS!")
        else:
            print("\n⚠️  SOME REACTIONS VIOLATE MASS CONSERVATION!")
            print("\nViolating reactions:")
            for r in results['reaction_results']:
                if not r['conserved']:
                    print(f"  Reaction {r['index']+1}: {r['reaction']}")
                    for error in r['errors']:
                        print(f"    - {error}")
    
    return results


def parse_matrix_file(filepath):
    """
    Parse polymer matrix file generated by coordinate_tbn_normaliz.py.
    
    Args:
        filepath: path to polymer matrix file
        
    Returns:
        tuple (matrix, monomer_descriptions)
    """
    matrix = []
    monomer_descriptions = []
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                # Extract monomer descriptions from comments
                if line.startswith('#   Column'):
                    # Format: "#   Column 1: a1* a2* b1* b2*"
                    if ':' in line:
                        desc = line.split(':', 1)[1].strip()
                        monomer_descriptions.append(desc)
                continue
            
            # Parse matrix row
            try:
                row = [int(x) for x in line.split()]
                matrix.append(row)
            except ValueError:
                print(f"Warning: Could not parse matrix row: {line}")
                continue
    
    return np.array(matrix), monomer_descriptions


def parse_polymer_names_file(filepath):
    """
    Parse polymer names file generated by coordinate_tbn_normaliz.py.
    
    Args:
        filepath: path to polymer names file
        
    Returns:
        dict mapping polymer indices to names (e.g., {0: "{C}", 1: "{[a1 a2]}"])
    """
    polymer_names = {}
    
    try:
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                
                # Format: "P1: {C}"
                if ':' in line:
                    parts = line.split(':', 1)
                    polymer_id = parts[0].strip()
                    polymer_name = parts[1].strip()
                    
                    # Extract index from P1, P2, etc.
                    if polymer_id.startswith('P'):
                        try:
                            idx = int(polymer_id[1:]) - 1  # Convert to 0-based
                            polymer_names[idx] = polymer_name
                        except ValueError:
                            continue
    except FileNotFoundError:
        # File doesn't exist, return empty dict
        pass
    
    return polymer_names


def main():
    parser = argparse.ArgumentParser(
        description="Verify mass conservation for TBN canonical reactions",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  python verify_conservation_of_mass.py tbn_hilbert_basis.txt --matrix-file tbn_polymer_matrix.txt
  
  python verify_conservation_of_mass.py tbn_hilbert_basis.txt --matrix-file tbn_polymer_matrix.txt --quiet
        """
    )
    
    parser.add_argument('hilbert_file', help='Hilbert basis file with reaction vectors')
    parser.add_argument('--matrix-file', required=True, help='Polymer matrix file from coordinate_tbn_normaliz.py')
    parser.add_argument('--polymer-names-file', help='Polymer names file from coordinate_tbn_normaliz.py (optional, auto-detected if not provided)')
    parser.add_argument('--quiet', action='store_true', help='Suppress detailed output')
    
    args = parser.parse_args()
    
    try:
        # Parse Hilbert basis
        print("Reading Hilbert basis file...")
        reactions = parse_hilbert_basis_file(args.hilbert_file)
        print(f"Found {reactions.shape[0]} reactions")
        
        # Read polymer matrix file
        print(f"\nReading polymer matrix file: {args.matrix_file}")
        polymer_matrix, monomer_descriptions = parse_matrix_file(args.matrix_file)
        print(f"Found {polymer_matrix.shape[0]} polymers, {polymer_matrix.shape[1]} monomer types")
        print("Monomer types (from TBN lines):")
        for i, desc in enumerate(monomer_descriptions):
            print(f"  {i+1}. {desc}")
        
        # Read polymer names if available
        polymer_names_dict = {}
        if args.polymer_names_file:
            print(f"\nReading polymer names file: {args.polymer_names_file}")
            polymer_names_dict = parse_polymer_names_file(args.polymer_names_file)
        else:
            # Try to find polymer names file automatically
            base_name = args.matrix_file.replace('_polymer_matrix.txt', '')
            auto_names_file = f"{base_name}_polymer_names.txt"
            polymer_names_dict = parse_polymer_names_file(auto_names_file)
            if polymer_names_dict:
                print(f"Found polymer names file: {auto_names_file}")
        
        # Build polymer list using names if available
        polymers = []
        for i in range(polymer_matrix.shape[0]):
            if i in polymer_names_dict:
                polymers.append(f"P{i+1}: {polymer_names_dict[i]}")
            else:
                polymers.append(f"P{i+1}")
        
        # Verify dimensions match
        if reactions.shape[1] != polymer_matrix.shape[0]:
            print(f"Error: Dimension mismatch!")
            print(f"  Reactions have {reactions.shape[1]} components")
            print(f"  Polymer matrix has {polymer_matrix.shape[0]} polymers")
            sys.exit(1)
        
        # Verify mass conservation
        results = verify_mass_conservation(reactions, polymer_matrix, monomer_descriptions, 
                                         polymers, verbose=not args.quiet)
        
        # Exit with appropriate code
        sys.exit(0 if results['all_conserved'] else 1)
        
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()