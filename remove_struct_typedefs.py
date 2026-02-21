#!/usr/bin/env python3
"""
Remove ALL typedef struct float_complex and double_complex definitions from BLAS files.
"""

import re
from pathlib import Path


def remove_struct_typedefs(filepath):
    """Remove any struct typedef definitions for float_complex and double_complex."""
    try:
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
    except:
        return False
    
    original = content
    
    # Remove ALL variations of struct typedef, regardless of formatting
    # This is aggressive but necessary given the corrupted files
    
    # Pattern 1: typedef struct { ... } float_complex;
    # Allow for newlines, multiple spaces
    content = re.sub(
        r'typedef\s+struct\s*\{[^}]*\}\s*float_complex\s*;',
        '',
        content,
        flags=re.DOTALL
    )
    content = re.sub(
        r'typedef\s+struct\s*\{[^}]*\}\s*double_complex\s*;',
        '',
        content,
        flags=re.DOTALL
    )
    
    # Pattern 2: Just lines that say "float_complex" or "double_complex" with typedef, remove them
    # More conservative: lines containing both "typedef" and "float_complex" (or double_complex)
    lines = content.split('\n')
    filtered_lines = []
    i = 0
    while i < len(lines):
        line = lines[i]
        # Skip lines that have typedef + float_complex or typedef + double_complex without being actual type uses
        if 'typedef' in line and ('float_complex' in line or 'double_complex' in line):
            # Check if this is a struct definition start
            if '{' in line or (i + 1 < len(lines) and '{' in lines[i + 1]):
                # Skip this and potentially next lines until we find the closing brace
                while i < len(lines):
                    if '}' in lines[i]:
                        i += 1
                        # Also skip the semicolon line
                        if i < len(lines) and lines[i].strip() in [';', '']:
                            i += 1
                        break
                    i += 1
                continue
        filtered_lines.append(line)
        i += 1
    
    content = '\n'.join(filtered_lines)
    
    if content != original:
        try:
            with open(filepath, 'w') as f:
                f.write(content)
            return True
        except:
            return False
    
    return False


def main():
    # Find all C files with complex types
    c_files = []
    for root_dir in ['src/blas', 'src/lapack']:
        for filepath in Path(root_dir).rglob('*.c'):
            c_files.append(filepath)
    
    fixed = 0
    checked = 0
    
    for filepath in sorted(c_files):
        try:
            content = open(filepath, 'r', encoding='utf-8', errors='ignore').read()
            if 'typedef struct' in content and ('float_complex' in content or 'double_complex' in content):
                checked += 1
                if remove_struct_typedefs(str(filepath)):
                    fixed += 1
                    print(f"Fixed: {filepath.name}")
        except:
            pass
    
    print(f"\nSummary: Checked {checked} files, fixed {fixed} files")


if __name__ == '__main__':
    main()

