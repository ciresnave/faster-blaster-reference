#!/usr/bin/env python3
"""
Fix broken dereference patterns from failed regex conversions.
Replace patterns like *(__imag__ and *(__real__ with correct accessor syntax.
"""
import os
import re
from pathlib import Path

comp_dir = Path("src/lapack/computational")
fixed_count = 0
failed_files = []

# Pattern 1: *(__imag__ expr ) -> __imag__ expr
# Pattern 2: *(__real__ expr ) -> __real__ expr
# These are the problematic conversions that put * before the function call

for c_file in sorted(comp_dir.glob("*.c")):
    try:
        content = c_file.read_text(encoding='utf-8', errors='replace')
        original = content
        
        # Fix *(__imag__ X) -> __imag__(X)
        content = re.sub(r'\*\(__imag__\s+([a-zA-Z_][a-zA-Z0-9_\[\]\.\-\>\*]*)\s*\)', 
                        r'__imag__(\1)', content)
        
        # Fix *(__real__ X) -> __real__(X)
        content = re.sub(r'\*\(__real__\s+([a-zA-Z_][a-zA-Z0-9_\[\]\.\-\>\*]*)\s*\)', 
                        r'__real__(\1)', content)
        
        # Also handle cases with pointer access like *(__imag__ *var)
        content = re.sub(r'\*\(__imag__\s+(\*[a-zA-Z_][a-zA-Z0-9_]*)\s*\)', 
                        r'__imag__(*\1)', content)
        
        content = re.sub(r'\*\(__real__\s+(\*[a-zA-Z_][a-zA-Z0-9_]*)\s*\)', 
                        r'__real__(*\1)', content)
        
        if content != original:
            c_file.write_text(content, encoding='utf-8')
            fixed_count += 1
            print(f"✓ {c_file.name}")
        
    except Exception as e:
        failed_files.append((c_file.name, str(e)))
        print(f"✗ {c_file.name}: {e}")

print(f"\n✅ Fixed {fixed_count} files")
if failed_files:
    print(f"⚠️  Failed on {len(failed_files)} files:")
    for fname, err in failed_files:
        print(f"  {fname}: {err}")

