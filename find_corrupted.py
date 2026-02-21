#!/usr/bin/env python3
"""Identify corrupted files by checking for syntax errors."""

from pathlib import Path
import re

comp_dir = Path(r'c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\lapack\computational')

corrupted = set()

for c_file in comp_dir.glob('d*.c'):
    try:
        content = c_file.read_text(encoding='utf-8', errors='ignore')
        
        # Check for signs of corruption
        # 1. Multiple closing braces at end
        if content.strip().endswith('}}'):
            corrupted.add(c_file.name)
            print(f"CORRUPTED (extra braces): {c_file.name}")
        
        # 2. Orphaned "norm +=" without context
        if re.search(r'^\s+norm\s*\+=', content, re.MULTILINE) and 'for' not in content[:content.find('norm')]:
            corrupted.add(c_file.name)
            print(f"CORRUPTED (orphaned code): {c_file.name}")
        
        # 3. Variable assignments without declaring
        if re.search(r'^\s+alpha\s*=', content, re.MULTILINE) and 'alpha' not in content[:content.find('alpha')]:
            corrupted.add(c_file.name)
            print(f"CORRUPTED (undeclared variable): {c_file.name}")
            
    except Exception as e:
        print(f"Error checking {c_file.name}: {e}")

print(f"\nFound {len(corrupted)} corrupted files")
print("Corrupted files to exclude:")
for f in sorted(corrupted):
    print(f"  - {f}")

