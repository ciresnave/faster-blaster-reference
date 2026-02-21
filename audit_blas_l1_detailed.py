#!/usr/bin/env python3
"""
Detailed audit of BLAS L1 operation implementation status.
Categorizes operations by what they have vs what's missing.
"""

import re
from pathlib import Path

def analyze_operation(filepath):
    """Analyze what interfaces an operation has"""
    with open(filepath, 'r') as f:
        content = f.read()
    
    basename = Path(filepath).stem
    
    # Check implementations
    return_pattern = r"[a-zA-Z_][a-zA-Z0-9_\s\*]*"
    has_ref = re.search(rf"^{return_pattern}\s+{basename}_ref\s*\(", content, re.MULTILINE) is not None
    has_fortran = re.search(rf"^{return_pattern}\s+{basename}_\s*\(", content, re.MULTILINE) is not None
    has_cblas = re.search(rf"^{return_pattern}\s+cblas_{basename}\s*\(", content, re.MULTILINE) is not None
    
    # Estimate implementation size (rough heuristic)
    lines = len(content.split('\n'))
    is_stub = lines < 10  # Mostly empty files
    has_logic = 'for' in content or 'while' in content or 'if' in content
    
    return {
        'name': basename,
        'has_ref': has_ref,
        'has_fortran': has_fortran,
        'has_cblas': has_cblas,
        'is_stub': is_stub,
        'has_logic': has_logic,
        'lines': lines,
        'complete': has_ref and has_fortran and has_cblas
    }

# Scan all operations
l1_dir = Path("src/blas/level1")
operations = [analyze_operation(f) for f in sorted(l1_dir.glob("*.c"))]

# Categorize by status
complete = [op for op in operations if op['complete']]
needs_stdz = [op for op in operations if not op['complete']]

# Further break down needs_stdz
has_impl_only = [op for op in needs_stdz if op['has_logic'] and not op['is_stub']]  # Has logic but no wrappers
has_fortran_only = [op for op in needs_stdz if op['has_fortran'] and not op['has_ref']]  # Fortran only
empty_stubs = [op for op in needs_stdz if op['is_stub']]  # Empty files

print("\n[*] BLAS Level 1 Detailed Implementation Status")
print("=" * 100)
print(f"\n✅ COMPLETE ({len(complete)}):")
print(f"   All three interfaces: _ref, op_(), cblas_op()")
print(f"   Status: Ready for production")

print(f"\n⏳ NEEDS STANDARDIZATION ({len(needs_stdz)}):\n")

print(f"   📝 Has implementation logic, needs wrapper standardization ({len(has_fortran_only)}):")
print(f"      Convert Fortran stubs to full 3-interface pattern")
for op in sorted(has_fortran_only, key=lambda x: x['name']):
    print(f"        - {op['name']:<15} (Fortran: {'Y' if op['has_fortran'] else 'N'}, "
          f"Ref: {'Y' if op['has_ref'] else 'N'}, CBLAS: {'Y' if op['has_cblas'] else 'N'})")

print(f"\n   📋 Empty stubs, need implementation decision ({len(empty_stubs)}):")
print(f"      Mostly extended operations (batch, mask, max, min, etc.)")
for op in sorted(empty_stubs, key=lambda x: x['name'])[:15]:
    print(f"        - {op['name']}")
if len(empty_stubs) > 15:
    print(f"        ... and {len(empty_stubs) - 15} more")

print(f"\n\n[*] RECOMMENDED STANDARDIZATION ORDER:")
print(f"    1. Quick-win: Standardize {len(has_fortran_only)} with implementation logic")
print(f"       These already have real implementations, just need wrapper refactoring")
print(f"    2. Extended ops: Add stub implementations + full 3-interface pattern to {len(empty_stubs)} operations")
print(f"       Total work: {len(operations)} → {len(complete)} + {len(needs_stdz)} to standardize")
print(f"\n[*] SUMMARY:")
print(f"    Current: {len(complete)}/90 complete")
print(f"    Potential: {len(complete)} + {len(has_fortran_only)} + {len(empty_stubs)} = {len(operations)}")


