#!/usr/bin/env python3
"""
Audit BLAS Level 1 operations to ensure they have all three interfaces:
1. _ref (primary implementation)
2. _ (Fortran wrapper)
3. cblas_ (CBLAS wrapper)
"""

import os
import re
from pathlib import Path

def check_operation(filepath):
    """Check if operation has all three interfaces"""
    with open(filepath, 'r') as f:
        content = f.read()
    
    # Extract base name (e.g., 'saxpy' from 'saxpy.c')
    basename = Path(filepath).stem
    
    # Check for the three interfaces
    has_ref = f"{basename}_ref" in content
    has_fortran = f"void {basename}_(const int" in content or f"void {basename}_(int" in content
    has_cblas = f"void cblas_{basename}" in content
    
    return {
        'file': basename,
        'ref': has_ref,
        'fortran': has_fortran,
        'cblas': has_cblas,
        'complete': has_ref and has_fortran and has_cblas
    }

# Scan level1
l1_dir = Path("src/blas/level1")
operations = []

for f in sorted(l1_dir.glob("*.c")):
    result = check_operation(f)
    operations.append(result)

# Report
print("\n🔍 BLAS Level 1 Interface Audit")
print("=" * 80)
print(f"{'Operation':<20} {'_ref':<8} {'Fortran':<10} {'CBLAS':<10} {'Complete':<10}")
print("-" * 80)

complete = 0
missing_ref = []
missing_fortran = []
missing_cblas = []

for op in operations:
    status = "✓" if op['complete'] else "✗"
    print(f"{op['file']:<20} {'✓' if op['ref'] else '✗':<8} {'✓' if op['fortran'] else '✗':<10} {'✓' if op['cblas'] else '✗':<10} {status:<10}")
    
    if op['complete']:
        complete += 1
    else:
        if not op['ref']:
            missing_ref.append(op['file'])
        if not op['fortran']:
            missing_fortran.append(op['file'])
        if not op['cblas']:
            missing_cblas.append(op['file'])

print("-" * 80)
print(f"\nSummary: {complete}/{len(operations)} operations complete")

if missing_ref:
    print(f"\n⚠️  Missing _ref implementations ({len(missing_ref)}):")
    for op in missing_ref[:10]:
        print(f"  - {op}")
    if len(missing_ref) > 10:
        print(f"  ... and {len(missing_ref) - 10} more")

if missing_fortran:
    print(f"\n⚠️  Missing Fortran wrappers ({len(missing_fortran)}):")
    for op in missing_fortran[:10]:
        print(f"  - {op}")
    if len(missing_fortran) > 10:
        print(f"  ... and {len(missing_fortran) - 10} more")

if missing_cblas:
    print(f"\n⚠️  Missing CBLAS wrappers ({len(missing_cblas)}):")
    for op in missing_cblas[:10]:
        print(f"  - {op}")
    if len(missing_cblas) > 10:
        print(f"  ... and {len(missing_cblas) - 10} more")
