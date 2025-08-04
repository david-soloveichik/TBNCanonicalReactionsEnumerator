#!/usr/bin/env python3
"""
Compute entropy loss and novelty for reactions from Hilbert basis output.

This script analyzes the output of coordinate_tbn_normaliz.py to calculate:
1. Entropy loss (e): Number of reactants minus number of products (with multiplicities)
2. Novelty (l): Number of off-target polymers produced (with multiplicities)

Usage:
    python compute_entropyloss_novelty.py tbn_hilbert_basis.txt
    python compute_entropyloss_novelty.py tbn_hilbert_basis.txt --on-target-file tbn_on-target.txt
    python compute_entropyloss_novelty.py tbn_hilbert_basis.txt --polymer-names tbn_polymer_names.txt

Author: Assistant
Date: 2025
"""

import argparse
import re
import os
import sys
from collections import defaultdict


def parse_hilbert_basis_file(filepath):
    """
    Parse Hilbert basis file to extract reaction vectors.
    
    Args:
        filepath: Path to Hilbert basis file
        
    Returns:
        list of lists where each inner list is a reaction vector
    """
    reactions = []
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            # Skip comments and empty lines
            if not line or line.startswith('#'):
                continue
            
            # Parse reaction vector
            values = [int(x) for x in line.split()]
            reactions.append(values)
    
    return reactions


def parse_polymer_names_file(filepath):
    """
    Parse polymer names mapping file.
    
    Args:
        filepath: Path to polymer names file
        
    Returns:
        dict mapping polymer index (0-based) to polymer string
    """
    polymer_names = {}
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            # Skip comments and empty lines
            if not line or line.startswith('#'):
                continue
            
            # Parse lines like "P1: {B}"
            match = re.match(r'P(\d+):\s*(.+)', line)
            if match:
                index = int(match.group(1)) - 1  # Convert to 0-based
                name = match.group(2)
                polymer_names[index] = name
    
    return polymer_names


def normalize_polymer_representation(polymer_str):
    """
    Normalize a polymer string for consistent matching.
    
    This ensures that the order of monomers doesn't matter for matching.
    For example, "{A, B, [a1* a2*]}" and "{B, [a1* a2*], A}" should match.
    
    Args:
        polymer_str: String like "{A, B, [a1* a2* b1* b2*]}"
        
    Returns:
        tuple (sorted_named_monomers_tuple, sorted_binding_complexes_tuple)
    """
    # Parse the polymer string
    named_monomers = []
    binding_complexes = []
    
    # Remove outer braces
    content = polymer_str.strip()
    if content.startswith('{') and content.endswith('}'):
        content = content[1:-1]
    
    # Split by commas not inside brackets
    parts = []
    current = []
    bracket_depth = 0
    
    for char in content:
        if char == '[':
            bracket_depth += 1
        elif char == ']':
            bracket_depth -= 1
        elif char == ',' and bracket_depth == 0:
            parts.append(''.join(current).strip())
            current = []
            continue
        current.append(char)
    
    if current:
        parts.append(''.join(current).strip())
    
    # Classify parts
    for part in parts:
        if part.startswith('[') and part.endswith(']'):
            # This is a binding complex
            sites = part[1:-1].split()
            binding_complexes.append(sites)
        else:
            # This is a named monomer
            named_monomers.append(part)
    
    # Sort named monomers and convert to tuple
    sorted_named_monomers = tuple(sorted(named_monomers))
    
    # Sort binding complexes by their sorted site lists
    sorted_binding_complexes = []
    for complex_sites in binding_complexes:
        sorted_sites = tuple(sorted(complex_sites))
        sorted_binding_complexes.append(sorted_sites)
    sorted_binding_complexes = tuple(sorted(sorted_binding_complexes))
    
    return sorted_named_monomers, sorted_binding_complexes


def parse_on_target_file(filepath):
    """
    Parse on-target polymers file to extract polymer definitions.
    
    Args:
        filepath: Path to file containing on-target polymers in stable_tbn format
        
    Returns:
        set of normalized polymer representations (sorted tuples)
    """
    on_target_polymers = set()
    
    if not os.path.exists(filepath):
        return on_target_polymers
    
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            # Skip comments and empty lines
            if not line or line.startswith('#'):
                continue
            
            # Normalize and add to set
            normalized = normalize_polymer_representation(line)
            on_target_polymers.add(normalized)
    
    return on_target_polymers


def calculate_entropy_loss(reaction_vector):
    """
    Calculate entropy loss for a reaction.
    
    Entropy loss = number of reactants - number of products (with multiplicities)
    
    Args:
        reaction_vector: List of integers representing the reaction
        
    Returns:
        int: entropy loss value
    """
    num_reactants = 0
    num_products = 0
    
    for coeff in reaction_vector:
        if coeff < 0:
            num_reactants += abs(coeff)
        elif coeff > 0:
            num_products += coeff
    
    return num_reactants - num_products


def calculate_novelty(reaction_vector, on_target_indices):
    """
    Calculate novelty for a reaction.
    
    Novelty = number of off-target polymers produced (with multiplicities)
    
    Args:
        reaction_vector: List of integers representing the reaction
        on_target_indices: Set of indices that are on-target polymers
        
    Returns:
        int: novelty value
    """
    novelty = 0
    
    for i, coeff in enumerate(reaction_vector):
        # Only count products (positive coefficients)
        if coeff > 0 and i not in on_target_indices:
            novelty += coeff
    
    return novelty


def format_reaction(reaction_vector, polymer_names=None):
    """
    Format a reaction vector into a human-readable string.
    
    Args:
        reaction_vector: List of integers representing the reaction
        polymer_names: Optional dict mapping indices to polymer names
        
    Returns:
        str: Formatted reaction string
    """
    reactants = []
    products = []
    
    for i, coeff in enumerate(reaction_vector):
        if coeff == 0:
            continue
        
        # Get polymer name
        if polymer_names and i in polymer_names:
            name = polymer_names[i]
        else:
            name = f"P{i+1}"
        
        # Add to appropriate list
        if coeff < 0:
            count = abs(coeff)
            if count == 1:
                reactants.append(name)
            else:
                reactants.append(f"{count} {name}")
        else:
            if coeff == 1:
                products.append(name)
            else:
                products.append(f"{coeff} {name}")
    
    # Format reaction
    reactants_str = " + ".join(reactants) if reactants else "∅"
    products_str = " + ".join(products) if products else "∅"
    
    return f"{reactants_str} → {products_str}"


def main():
    parser = argparse.ArgumentParser(
        description='Compute entropy loss and novelty for reactions from Hilbert basis output.'
    )
    parser.add_argument(
        'hilbert_basis',
        help='Path to Hilbert basis file (e.g., tbn_hilbert_basis.txt)'
    )
    parser.add_argument(
        '--polymer-names',
        help='Path to polymer names mapping file (auto-detected if not specified)'
    )
    parser.add_argument(
        '--on-target-file',
        help='Path to on-target polymers file (auto-detected if not specified)'
    )
    parser.add_argument(
        '--output',
        help='Output file path (default: print to stdout)'
    )
    parser.add_argument(
        '--verbose',
        action='store_true',
        help='Show detailed polymer names in reactions'
    )
    
    args = parser.parse_args()
    
    # Auto-detect files if not specified
    base_dir = os.path.dirname(args.hilbert_basis)
    base_name = os.path.basename(args.hilbert_basis).replace('_hilbert_basis.txt', '')
    
    if not args.polymer_names:
        polymer_names_file = os.path.join(base_dir, f"{base_name}_polymer_names.txt")
        if os.path.exists(polymer_names_file):
            args.polymer_names = polymer_names_file
            print(f"Auto-detected polymer names file: {args.polymer_names}")
    
    if not args.on_target_file:
        on_target_file = os.path.join(base_dir, f"{base_name}_on-target.txt")
        if os.path.exists(on_target_file):
            args.on_target_file = on_target_file
            print(f"Auto-detected on-target file: {args.on_target_file}")
    
    # Parse input files
    print(f"\nReading Hilbert basis from: {args.hilbert_basis}")
    reactions = parse_hilbert_basis_file(args.hilbert_basis)
    print(f"Found {len(reactions)} reactions")
    
    # Parse polymer names if available
    polymer_names = {}
    if args.polymer_names:
        print(f"\nReading polymer names from: {args.polymer_names}")
        polymer_names = parse_polymer_names_file(args.polymer_names)
        print(f"Found {len(polymer_names)} polymer definitions")
    
    # Parse on-target polymers
    on_target_polymers = set()
    on_target_indices = set()
    
    if args.on_target_file:
        print(f"\nReading on-target polymers from: {args.on_target_file}")
        on_target_polymers = parse_on_target_file(args.on_target_file)
        print(f"Found {len(on_target_polymers)} on-target polymer definitions")
        
        # Map normalized polymers to indices
        for idx, name in polymer_names.items():
            normalized = normalize_polymer_representation(name)
            if normalized in on_target_polymers:
                on_target_indices.add(idx)
        
        print(f"Identified {len(on_target_indices)} on-target polymer indices")
    
    # Prepare output
    output_lines = []
    output_lines.append("# Entropy Loss and Novelty Analysis")
    output_lines.append(f"# Hilbert basis: {args.hilbert_basis}")
    if args.on_target_file:
        output_lines.append(f"# On-target polymers: {args.on_target_file}")
    output_lines.append(f"# Number of reactions: {len(reactions)}")
    output_lines.append("#")
    output_lines.append("# Columns: Reaction_ID, Entropy_Loss (e), Novelty (l), Reaction")
    output_lines.append("#")
    
    # Analyze each reaction and track worst-case ratio
    reaction_data = []
    worst_case_ratio = float('inf')
    worst_case_reaction = None
    
    for i, reaction in enumerate(reactions):
        entropy_loss = calculate_entropy_loss(reaction)
        novelty = calculate_novelty(reaction, on_target_indices)
        
        # Calculate e/l ratio (handle division by zero)
        if novelty > 0:
            ratio = entropy_loss / novelty
            if ratio < worst_case_ratio:
                worst_case_ratio = ratio
                worst_case_reaction = i + 1  # 1-based indexing
        
        if args.verbose:
            reaction_str = format_reaction(reaction, polymer_names)
        else:
            reaction_str = format_reaction(reaction)
        
        output_line = f"R{i+1}\te={entropy_loss}\tl={novelty}\t{reaction_str}"
        output_lines.append(output_line)
        
        # Store for later analysis
        reaction_data.append((i+1, entropy_loss, novelty, ratio if novelty > 0 else float('inf')))
    
    # Add worst-case analysis to output
    output_lines.append("#")
    if worst_case_reaction is not None:
        output_lines.append(f"# Worst-case entropy-loss/novelty ratio: R{worst_case_reaction} with e/l = {worst_case_ratio:.3f}")
        output_lines.append(f"# This reaction has the smallest ratio of entropy loss to novelty.")
    else:
        output_lines.append("# No worst-case ratio calculated (all reactions have novelty = 0)")
    output_lines.append("#")
    
    # Output results
    output_text = "\n".join(output_lines)
    
    if args.output:
        with open(args.output, 'w') as f:
            f.write(output_text)
        print(f"\nResults saved to: {args.output}")
    else:
        print("\n" + output_text)
    
    # Summary statistics
    print(f"\nSummary:")
    entropy_losses = [data[1] for data in reaction_data]
    novelties = [data[2] for data in reaction_data]
    ratios = [data[3] for data in reaction_data if data[3] != float('inf')]
    
    print(f"  Entropy loss range: {min(entropy_losses)} to {max(entropy_losses)}")
    print(f"  Novelty range: {min(novelties)} to {max(novelties)}")
    print(f"  Average entropy loss: {sum(entropy_losses)/len(entropy_losses):.2f}")
    print(f"  Average novelty: {sum(novelties)/len(novelties):.2f}")
    
    if ratios:
        print(f"  E/L ratio range: {min(ratios):.3f} to {max(ratios):.3f}")
        print(f"  Average E/L ratio: {sum(ratios)/len(ratios):.3f}")
        if worst_case_reaction is not None:
            print(f"  Worst-case reaction: R{worst_case_reaction} (e/l = {worst_case_ratio:.3f})")
    else:
        print(f"  E/L ratios: N/A (all reactions have novelty = 0)")


if __name__ == "__main__":
    main()