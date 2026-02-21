#!/usr/bin/env python3
"""
Comprehensive fix for broken __imag__/__real__ syntax.
The core problem: previous regex added * before __imag__/__real__ which is wrong.
These should be used as unary operators on values, not dereferenced.
"""
import os
import re
from pathlib import Path

comp_dir = Path("src/lapack/computational")
fixed_count = 0

for c_file in sorted(comp_dir.glob("c*.c")) + sorted(comp_dir.glob("z*.c")):
    try:
        content = c_file.read_text(encoding='utf-8', errors='replace')
        original = content
        
        # Pattern 1: Remove spurious * before __imag__/__real__ when followed by complex value
        # *(__imag__ X) should be __imag__(X)
        # *(__real__ X) should be __real__(X)
        # This handles the most common case
        while '*(__imag__' in content or '*(__real__' in content:
            # Handle: *(__imag__ something)
            # Extract the full expression and fix it
            content = re.sub(
                r'\*\((__imag__\s*[a-zA-Z_][a-zA-Z0-9_\[\]\.\*]*)\)',
                r'(\1)',
                content,
                count=1
            )
            # Handle: *(__real__ something)
            content = re.sub(
                r'\*\((__real__\s*[a-zA-Z_][a-zA-Z0-9_\[\]\.\*]*)\)',
                r'(\1)',
                content,
                count=1
            )
            
            # If no more replacements, break to avoid infinite loop
            if '*(__imag__' not in content and '*(__real__' not in content:
                break
        
        if content != original:
            c_file.write_text(content, encoding='utf-8')
            fixed_count += 1
            # Count changes
            orig_imag = original.count('*(__imag__')
            orig_real = original.count('*(__real__')
            print(f"✓ {c_file.name}: fixed {orig_imag + orig_real} dereference patterns")
        
    except Exception as e:
        print(f"✗ {c_file.name}: {e}")

print(f"\n✅ Fixed {fixed_count} files")

