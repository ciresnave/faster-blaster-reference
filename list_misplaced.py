#!/usr/bin/env python3
"""
List all misplaced operations with their locations and categories.
"""

import os
import re
from pathlib import Path
from collections import defaultdict

# Base paths
SUPERSET_FILE = Path("c:/Users/cires/OneDrive/Documents/projects/faster-blaster/BLAS_LAPACK_SUPERSET.md")
IMPL_BASE = Path("c:/Users/cires/OneDrive/Documents/projects/blas-lapack-reference/src")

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

def main():
    """List all misplaced operations."""
    print("Extracting operations from BLAS_LAPACK_SUPERSET.md...")
    superset_ops = extract_operations_from_superset(SUPERSET_FILE)
    
    print("Scanning implementation directories...")
    impl_files = find_implementation_files(IMPL_BASE)
    
    categories = [
        ('blas_l1', 'BLAS Level 1'),
        ('blas_l2', 'BLAS Level 2'),
        ('blas_l3', 'BLAS Level 3'),
        ('lapack_driver', 'LAPACK Driver'),
        ('lapack_computational', 'LAPACK Computational'),
        ('lapack_auxiliary', 'LAPACK Auxiliary')
    ]
    
    all_misplaced = []
    
    for cat_key, cat_name in categories:
        expected = set(superset_ops[cat_key])
        found = impl_files[cat_key]
        missing = expected - found
        
        for op in missing:
            location = find_operation_anywhere(IMPL_BASE, op)
            if location:
                all_misplaced.append((cat_name, op, location))
    
    print(f"\n=== ALL {len(all_misplaced)} MISPLACED OPERATIONS ===\n")
    
    # Group by expected category and actual location
    by_category = defaultdict(lambda: defaultdict(list))
    for expected_cat, op, location in all_misplaced:
        actual_cat = '/'.join(location.split('\\')[:2])  # Get lapack\drivers, blas\level1, etc.
        by_category[expected_cat][actual_cat].append(op)
    
    for expected_cat in sorted(by_category.keys()):
        print(f"\n{expected_cat}:")
        for actual_location in sorted(by_category[expected_cat].keys()):
            ops = sorted(by_category[expected_cat][actual_location])
            print(f"  Found in {actual_location}: {len(ops)} operations")
            for op in ops:
                print(f"    - {op}")

if __name__ == '__main__':
    main()

