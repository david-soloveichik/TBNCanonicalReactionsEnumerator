#!/usr/bin/env python3
"""
Verify that Hilbert basis elements satisfy the linear system constraints.

This script checks whether the computed Hilbert basis elements are valid by:
1. Verifying monomer conservation (A*x = 0)
2. Verifying on-target constraints (S*x <= 0)
3. Checking non-negativity of all components
4. Optionally checking for minimality

Usage:
    python verify_hilbert_basis.py polymers.txt num_on_target hilbert_basis.txt
"""

import argparse
import numpy as np
import sys
from polymer_to_normaliz import parse_polymer_file, construct_matrices


def parse_hilbert_basis_file(filename):
    """
    Read Hilbert basis elements from file.
    
    Args:
        filename: path to file containing Hilbert basis elements
        
    Returns:
        numpy array of shape (n_elements, n_polymers)
    """
    basis_elements = []
    
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            # Skip comments and empty lines
            if not line or line.startswith('#'):
                continue
            
            # Parse the vector
            try:
                vector = [int(x) for x in line.split()]
                basis_elements.append(vector)
            except ValueError as e:
                print(f"Error parsing line: {line}")
                print(f"  {e}")
                continue
    
    if not basis_elements:
        print("Error: No Hilbert basis elements found in file")
        return None
    
    return np.array(basis_elements)


def verify_monomer_conservation(A, x, tolerance=1e-10):
    """
    Verify that A*x = 0 (monomer conservation).
    
    Args:
        A: monomer composition matrix (m x n)
        x: Hilbert basis element (n x 1)
        tolerance: numerical tolerance for equality check
        
    Returns:
        tuple (is_valid, residual_vector)
    """
    residual = A @ x
    is_valid = np.allclose(residual, 0, atol=tolerance)
    return is_valid, residual


def verify_on_target_constraint(S, x):
    """
    Verify that S*x <= 0 (on-target polymers don't increase).
    
    Args:
        S: on-target selection matrix (s x n)
        x: Hilbert basis element (n x 1)
        
    Returns:
        tuple (is_valid, constraint_values)
    """
    values = S @ x
    is_valid = np.all(values <= 0)
    return is_valid, values


def verify_non_negativity(x):
    """
    Verify that all components of x are non-negative.
    
    Note: For reaction vectors in polymer systems, negative values
    represent consumption, so this check may not be applicable.
    
    Args:
        x: Hilbert basis element
        
    Returns:
        bool
    """
    return np.all(x >= 0)


def check_minimality(basis_elements):
    """
    Check if basis elements appear to be minimal.
    
    A basis element is minimal if it cannot be written as a sum of
    other basis elements.
    
    Args:
        basis_elements: array of all basis elements
        
    Returns:
        list of potentially non-minimal elements (indices)
    """
    n_elements = len(basis_elements)
    potentially_non_minimal = []
    
    for i in range(n_elements):
        element = basis_elements[i]
        
        # Check if element can be expressed as sum of others
        for j in range(n_elements):
            if i == j:
                continue
            
            other = basis_elements[j]
            # Check if element - other is still non-negative and could be in basis
            diff = element - other
            if np.all(diff >= 0) and not np.array_equal(diff, 0):
                # element might be non-minimal
                potentially_non_minimal.append(i)
                break
    
    return potentially_non_minimal


def verify_hilbert_basis(polymers, num_on_target, basis_elements, verbose=True):
    """
    Verify all Hilbert basis elements against the linear system.
    
    Args:
        polymers: polymer composition matrix
        num_on_target: number of on-target polymers
        basis_elements: array of Hilbert basis elements
        verbose: print detailed output
        
    Returns:
        dict with verification results
    """
    # Construct constraint matrices
    A, S = construct_matrices(polymers, num_on_target)
    n_polymers = polymers.shape[0]
    
    results = {
        'n_elements': len(basis_elements),
        'n_polymers': n_polymers,
        'n_monomers': polymers.shape[1],
        'n_on_target': num_on_target,
        'all_valid': True,
        'element_results': []
    }
    
    if verbose:
        print("\n" + "="*60)
        print("HILBERT BASIS VERIFICATION")
        print("="*60)
        print(f"Number of polymers: {n_polymers}")
        print(f"Number of monomer types: {polymers.shape[1]}")
        print(f"Number of on-target polymers: {num_on_target}")
        print(f"Number of Hilbert basis elements: {len(basis_elements)}")
        print("="*60)
    
    # Verify each basis element
    for idx, element in enumerate(basis_elements):
        if verbose:
            print(f"\nElement {idx + 1}: {element}")
            print("-" * 40)
        
        element_result = {
            'index': idx,
            'element': element.tolist(),
            'valid': True,
            'errors': []
        }
        
        # Note: We skip non-negativity check for reaction vectors
        # as negative values represent consumption of polymers
        
        # Check monomer conservation
        conserved, residual = verify_monomer_conservation(A, element)
        if not conserved:
            element_result['valid'] = False
            element_result['errors'].append(f"Monomer conservation violated: residual = {residual}")
            if verbose:
                print(f"❌ Monomer conservation (A*x = 0): FAILED")
                print(f"   Residual: {residual}")
                print("   Expected: all zeros")
        else:
            if verbose:
                print("✓ Monomer conservation (A*x = 0): PASSED")
        
        # Check on-target constraint
        on_target_ok, values = verify_on_target_constraint(S, element)
        if not on_target_ok:
            element_result['valid'] = False
            element_result['errors'].append(f"On-target constraint violated: values = {values}")
            if verbose:
                print(f"❌ On-target constraint (S*x ≤ 0): FAILED")
                print(f"   Values: {values}")
                print("   Expected: all ≤ 0")
        else:
            if verbose:
                print(f"✓ On-target constraint (S*x ≤ 0): PASSED")
                print(f"   Values: {values}")
        
        # Interpretation
        if verbose and element_result['valid']:
            print("\nInterpretation:")
            consumed = []
            produced = []
            for i, val in enumerate(element):
                if val < 0:
                    consumed.append(f"P{i+1}: {-val}")
                elif val > 0:
                    produced.append(f"P{i+1}: {val}")
            
            if consumed:
                print(f"  Consumes: {', '.join(consumed)}")
            if produced:
                print(f"  Produces: {', '.join(produced)}")
        
        results['element_results'].append(element_result)
        if not element_result['valid']:
            results['all_valid'] = False
    
    # Check minimality
    if verbose:
        print("\n" + "="*60)
        print("MINIMALITY CHECK")
        print("="*60)
        non_minimal = check_minimality(basis_elements)
        if non_minimal:
            print(f"⚠️  Potentially non-minimal elements: {[i+1 for i in non_minimal]}")
        else:
            print("✓ All elements appear to be minimal")
    
    # Summary
    if verbose:
        print("\n" + "="*60)
        print("SUMMARY")
        print("="*60)
        valid_count = sum(1 for r in results['element_results'] if r['valid'])
        print(f"Valid elements: {valid_count}/{len(basis_elements)}")
        
        if results['all_valid']:
            print("\n✅ ALL HILBERT BASIS ELEMENTS ARE VALID!")
        else:
            print("\n❌ SOME HILBERT BASIS ELEMENTS ARE INVALID!")
            print("\nInvalid elements:")
            for r in results['element_results']:
                if not r['valid']:
                    print(f"  Element {r['index']+1}: {r['element']}")
                    for error in r['errors']:
                        print(f"    - {error}")
    
    return results


def main():
    parser = argparse.ArgumentParser(
        description="Verify Hilbert basis elements against linear system constraints",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  python verify_hilbert_basis.py test_polymers.txt 3 test_hilbert_basis.txt
  
  python verify_hilbert_basis.py polymers.txt 5 hilbert_basis.txt --quiet
        """
    )
    
    parser.add_argument('polymer_file', help='Input file with polymer data')
    parser.add_argument('num_on_target', type=int,
                       help='Number of on-target polymers (first s polymers)')
    parser.add_argument('hilbert_file', help='File containing Hilbert basis elements')
    parser.add_argument('--quiet', action='store_true',
                       help='Suppress detailed output')
    
    args = parser.parse_args()
    
    # Read polymer data
    polymers = parse_polymer_file(args.polymer_file)
    
    # Read Hilbert basis
    basis_elements = parse_hilbert_basis_file(args.hilbert_file)
    if basis_elements is None:
        sys.exit(1)
    
    # Verify dimensions match
    if basis_elements.shape[1] != polymers.shape[0]:
        print(f"Error: Dimension mismatch!")
        print(f"  Polymers: {polymers.shape[0]} polymers")
        print(f"  Hilbert basis elements: {basis_elements.shape[1]} components")
        sys.exit(1)
    
    # Run verification
    results = verify_hilbert_basis(polymers, args.num_on_target, basis_elements, 
                                  verbose=not args.quiet)
    
    # Exit with appropriate code
    sys.exit(0 if results['all_valid'] else 1)


if __name__ == "__main__":
    main()