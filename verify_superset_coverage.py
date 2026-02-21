#!/usr/bin/env python3
"""
Comprehensive verification script to cross-check every operation listed in
BLAS_LAPACK_SUPERSET.md against the faster-blaster-reference implementation.
"""

import os
import re
from pathlib import Path
from collections import defaultdict

# Base paths
SUPERSET_FILE = Path("c:/Users/cires/OneDrive/Documents/projects/faster-blaster/BLAS_LAPACK_SUPERSET.md")
IMPL_BASE = Path("c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/src")

def extract_operations_from_superset(filepath):
    """Extract all operation names from the superset markdown file."""
    operations = {
        'blas_l1': [],
        'blas_l2': [],
        'blas_l3': [],
        'lapack_driver': [],
        'lapack_computational': [],
        'lapack_auxiliary': []
    }
    
    current_section = None
    
    with open(filepath, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            
            # Detect section headers
            if 'BLAS LEVEL 1' in line.upper():
                current_section = 'blas_l1'
            elif 'BLAS LEVEL 2' in line.upper():
                current_section = 'blas_l2'
            elif 'BLAS LEVEL 3' in line.upper():
                current_section = 'blas_l3'
            elif 'LAPACK DRIVER' in line.upper() and 'ROUTINES' in line.upper():
                current_section = 'lapack_driver'
            elif 'LAPACK COMPUTATIONAL' in line.upper() and 'ROUTINES' in line.upper():
                current_section = 'lapack_computational'
            elif 'LAPACK AUXILIARY' in line.upper() and 'ROUTINES' in line.upper():
                current_section = 'lapack_auxiliary'
            
            # Extract operation names (pattern: `OPNAME`)
            # Look for numbered list items with operation names
            if current_section and re.match(r'^\d+\.', line):
                matches = re.findall(r'`([A-Z][A-Z0-9]+)`', line)
                for match in matches:
                    # Skip section keywords and 2-letter codes (these are categories)
                    if match not in ['BLAS', 'LAPACK', 'TOTAL', 'LEVEL'] and len(match) > 2:
                        operations[current_section].append(match.lower())
    
    return operations

def find_implementation_files(base_path):
    """Find all implementation files across the implementation directory tree."""
    impl_files = defaultdict(set)
    
    # Search in each subdirectory
    search_dirs = {
        'blas_l1': base_path / 'blas' / 'level1',
        'blas_l2': base_path / 'blas' / 'level2',
        'blas_l3': base_path / 'blas' / 'level3',
        'lapack_driver': base_path / 'lapack' / 'drivers',
        'lapack_computational': base_path / 'lapack' / 'computational',
        'lapack_auxiliary': base_path / 'lapack' / 'auxiliary'
    }
    
    for category, dir_path in search_dirs.items():
        if dir_path.exists():
            for c_file in dir_path.glob('*.c'):
                # Extract operation name (filename without .c)
                op_name = c_file.stem
                impl_files[category].add(op_name)
    
    return impl_files

def find_operation_anywhere(base_path, op_name):
    """Search for an operation file anywhere in the implementation tree."""
    for c_file in base_path.rglob(f'{op_name}.c'):
        return str(c_file.relative_to(base_path))
    return None

def verify_coverage():
    """Main verification function."""
    print("=" * 80)
    print("CROSS-REFERENCE VERIFICATION")
    print("BLAS_LAPACK_SUPERSET.md vs. faster-blaster-reference Implementation")
    print("=" * 80)
    print()
    
    # Extract operations from superset
    print("Extracting operations from BLAS_LAPACK_SUPERSET.md...")
    superset_ops = extract_operations_from_superset(SUPERSET_FILE)
    
    # Find implementation files
    print("Scanning implementation directories...")
    impl_files = find_implementation_files(IMPL_BASE)
    
    # Verify each category
    categories = [
        ('blas_l1', 'BLAS Level 1'),
        ('blas_l2', 'BLAS Level 2'),
        ('blas_l3', 'BLAS Level 3'),
        ('lapack_driver', 'LAPACK Driver'),
        ('lapack_computational', 'LAPACK Computational'),
        ('lapack_auxiliary', 'LAPACK Auxiliary')
    ]
    
    all_missing = []
    all_misplaced = []
    
    for cat_key, cat_name in categories:
        print(f"\n{cat_name}:")
        print("-" * 80)
        
        expected = set(superset_ops[cat_key])
        found = impl_files[cat_key]
        
        # Find missing operations
        missing = expected - found
        
        # For missing operations, search elsewhere
        truly_missing = []
        misplaced = []
        
        for op in missing:
            location = find_operation_anywhere(IMPL_BASE, op)
            if location:
                misplaced.append((op, location))
            else:
                truly_missing.append(op)
        
        print(f"  Expected: {len(expected)} operations")
        print(f"  Found in correct directory: {len(found)} operations")
        print(f"  Found in other directories: {len(misplaced)} operations")
        print(f"  Truly missing: {len(truly_missing)} operations")
        
        if misplaced:
            print(f"\n  Operations found in wrong directory:")
            for op, loc in sorted(misplaced)[:10]:  # Show first 10
                print(f"    - {op}: found at {loc}")
            if len(misplaced) > 10:
                print(f"    ... and {len(misplaced) - 10} more")
        
        if truly_missing:
            print(f"\n  Truly missing operations:")
            for op in sorted(truly_missing)[:10]:  # Show first 10
                print(f"    - {op}")
            if len(truly_missing) > 10:
                print(f"    ... and {len(truly_missing) - 10} more")
        
        all_missing.extend([(cat_name, op) for op in truly_missing])
        all_misplaced.extend([(cat_name, op, loc) for op, loc in misplaced])
    
    # Summary
    print("\n" + "=" * 80)
    print("SUMMARY")
    print("=" * 80)
    
    total_expected = sum(len(superset_ops[cat]) for cat, _ in categories)
    total_truly_missing = len(all_missing)
    total_misplaced = len(all_misplaced)
    
    print(f"\nTotal operations in superset: {total_expected}")
    print(f"Operations found but misplaced: {total_misplaced}")
    print(f"Operations truly missing: {total_truly_missing}")
    print(f"Coverage: {((total_expected - total_truly_missing) / total_expected * 100):.2f}%")
    
    if all_missing:
        print(f"\n{total_truly_missing} operations are completely missing:")
        for cat, op in sorted(all_missing):
            print(f"  [{cat}] {op}")
    
    if not all_missing and not all_misplaced:
        print("\n✅ ALL OPERATIONS FROM SUPERSET ARE IMPLEMENTED!")
        print("   Some may be in different directories than expected, but all exist.")
    elif not all_missing:
        print("\n✅ ALL OPERATIONS ARE IMPLEMENTED!")
        print(f"   However, {total_misplaced} operations are in different directories than expected.")
    
    return total_expected, total_truly_missing, total_misplaced

if __name__ == '__main__':
    verify_coverage()

