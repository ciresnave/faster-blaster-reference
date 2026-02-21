#!/usr/bin/env python3
"""
Fix complex BLAS files to use C23 native complex types instead of struct definitions.
"""

import re
from pathlib import Path


def fix_complex_blas_file(filepath):
    """Remove struct definitions that conflict with typedef."""
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
    except:
        return False
    
    original = content
    
    # Remove struct typedef definitions for float_complex and double_complex
    # These conflict with the typedef from blas_complex.h
    content = re.sub(
        r'typedef\s+struct\s*\{\s*float\s+real\s*,\s*imag\s*;\s*\}\s+float_complex\s*;',
        '',
        content
    )
    content = re.sub(
        r'typedef\s+struct\s*\{\s*double\s+real\s*,\s*imag\s*;\s*\}\s+double_complex\s*;',
        '',
        content
    )
    
    # Replace .real and .imag member access with __real__() and __imag__()
    # This is tricky because we need to handle both reads and writes
    
    # For reads: z.real -> __real__(z)
    # But be careful not to match things like "sinf.real" etc.
    
    # Match pattern: identifier.real or identifier.imag where identifier is a variable
    # Variable-like pattern: [a-zA-Z_][a-zA-Z0-9_]*
    # But we also need to handle array accesses like arr[i].real
    
    # Replace arr[...].real with __real__(arr[...])
    content = re.sub(
        r'(\w+\[[^\]]*\])\.real\b',
        r'__real__(\1)',
        content
    )
    content = re.sub(
        r'(\w+\[[^\]]*\])\.imag\b',
        r'__imag__(\1)',
        content
    )
    
    # Replace simple variable.real with __real__(variable)
    content = re.sub(
        r'\b([a-zA-Z_]\w*)\.real\b',
        r'__real__(\1)',
        content
    )
    content = re.sub(
        r'\b([a-zA-Z_]\w*)\.imag\b',
        r'__imag__(\1)',
        content
    )
    
    if content != original:
        try:
            with open(filepath, 'w') as f:
                f.write(content)
            return True
        except:
            return False
    
    return False


def main():
    # Find all complex BLAS files
    blas_dirs = [
        Path('src/blas/level1'),
        Path('src/blas/level2'),
        Path('src/blas/level3'),
    ]
    
    fixed = 0
    total = 0
    
    for blas_dir in blas_dirs:
        if not blas_dir.exists():
            continue
        
        # Find c*.c and z*.c files
        for filepath in blas_dir.glob('[cz]*.c'):
            total += 1
            if fix_complex_blas_file(str(filepath)):
                fixed += 1
                print(f"Fixed: {filepath.name}")
    
    print(f"\nSummary: Fixed {fixed}/{total} complex BLAS files")


if __name__ == '__main__':
    main()

