#!/usr/bin/env python3
"""
Scan BLAS Level 2 implementations to identify real code vs stubs.
"""

import os
import re
from pathlib import Path

blas_l2_dir = Path("src/blas/level2")
print("📋 BLAS Level 2 Implementation Status\n")
print(f"Scanning: {blas_l2_dir}\n")

# Collect all .c files
files = sorted([f for f in blas_l2_dir.glob("*.c")])

# Categorize
real = []
stub = []
unknown = []

stub_indicators = [
    r'TODO',
    r'stub',
    r'unimplemented',
    r'not yet implemented',
    r'FIXME',
    r'placeholder',
]

for filepath in files:
    name = filepath.stem
    
    try:
        content = filepath.read_text()
        lines = len(content.splitlines())
        
        # Check for stub indicators
        is_stub = any(re.search(indicator, content, re.IGNORECASE) for indicator in stub_indicators)
        is_too_small = lines < 15
        
        if is_stub or is_too_small:
            stub.append((name, lines))
        else:
            real.append((name, lines))
    except Exception as e:
        unknown.append((name, str(e)))

# Print results
print("✅ REAL IMPLEMENTATIONS (Ready to wrap):\n")
for name, lines in real:
    print(f"  ✅ {name:15} ({lines:3} lines)")

print(f"\n❌ STUBS (Need implementation):\n")
for name, lines in stub:
    print(f"  ❌ {name:15} ({lines:3} lines)")

if unknown:
    print(f"\n⚠️  UNKNOWN (Errors reading):\n")
    for name, error in unknown:
        print(f"  ⚠️  {name:15} - {error}")

print(f"\n{'='*50}")
print(f"Summary: {len(real)} real, {len(stub)} stubs, {len(unknown)} unknown")
print(f"Total: {len(real) + len(stub) + len(unknown)} files")

# Suggest next operations to wrap
print(f"\n{'='*50}")
print("🎯 SUGGESTED NEXT OPERATIONS TO WRAP:\n")
priority_ops = [
    'sgbmv', 'dgbmv', 'sger', 'dger', 
    'ssymv', 'dsymv', 'strmv', 'dtrmv'
]

next_real = [name for name, _ in real if name in priority_ops]
if next_real:
    for i, name in enumerate(next_real[:5], 1):
        print(f"  {i}. {name.upper()} - Add wrapper to blas_l2_fortran_wrappers.c")
else:
    print("  (Check file list above for available implementations)")

print()

