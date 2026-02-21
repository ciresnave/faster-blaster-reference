#!/usr/bin/env python3
"""
Fix complex number syntax in LAPACK files to use correct C99 __real__/__imag__ operators.

The issue: Earlier regex replacements created malformed syntax like:
  - (__real__ xi)__real__(yj)   -> should be: (__real__ xi) * (__real__ yj)
  - __imag__ a[...]              -> should be: __imag__(a[...])
  - *(__imag__ ...)              -> should be: __imag__(...)

Clang's C99 complex support uses:
  - __real__(z) to get real part of z
  - __imag__(z) to get imaginary part of z
  - These are unary operators/functions that can be used in expressions
"""

import re
import os
from pathlib import Path


def fix_complex_file(filepath):
    """Fix complex number syntax in a single file."""
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
    except Exception as e:
        print(f"  Error reading {filepath}: {e}")
        return False
    
    original = content
    
    # Fix 1: (__real__ x)__real__(y) -> (__real__ x) * (__real__ y)
    #  Pattern: closing paren directly followed by __real__ or __imag__
    content = re.sub(
        r'\)(\s*)(__(?:real|imag)__)',
        r') * $2',
        content
    )
    
    # Fix 2: __imag__ x[...] -> __imag__(x[...])
    # Pattern: __imag__ or __real__ followed by space and identifier/bracket (not paren)
    # This is tricky because we need to match the full subscript
    # Match: __imag__ IDENTIFIER
    content = re.sub(
        r'__imag__\s+([a-zA-Z_]\w*\[[^\]]*\])',
        r'__imag__(\1)',
        content
    )
    content = re.sub(
        r'__real__\s+([a-zA-Z_]\w*\[[^\]]*\])',
        r'__real__(\1)',
        content
    )
    
    # Fix 3: __imag__(expr) followed by )( with no operator between
    # This is for cases where struct syntax is being used but we have function calls
    # Match: (__real__ expr) with ) directly followed by ( for another __real__/__imag__
    # Already handled by Fix 1
    
    # Fix 4: Remove spurious dereference: *(__imag__  -> __imag__
    # Already done in previous step but let's ensure
    content = re.sub(r'\*(\s*)(__(?:real|imag)__)', r'$2', content)
    
    # Fix 5: Ensure proper parentheses in struct initialization
    # This is complex to auto-fix, so we'll log these
    
    if content != original:
        try:
            with open(filepath, 'w', encoding='utf-8') as f:
                f.write(content)
            return True
        except Exception as e:
            print(f"  Error writing {filepath}: {e}")
            return False
    
    return False


def main():
    comp_dir = Path('src/lapack/computational')
    if not comp_dir.exists():
        print(f"Error: {comp_dir} does not exist")
        return
    
    c_files = sorted(comp_dir.glob('*.c'))
    fixed_count = 0
    
    for filepath in c_files:
        if filepath.name[0] not in 'cdszghkls':  # Complex types
            continue
        
        if fix_complex_file(str(filepath)):
            fixed_count += 1
            print(f"Fixed: {filepath.name}")
    
    print(f"\nTotal files fixed: {fixed_count}/{len(c_files)}")


if __name__ == '__main__':
    main()

