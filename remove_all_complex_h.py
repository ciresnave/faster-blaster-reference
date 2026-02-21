#!/usr/bin/env python3
"""Remove all #include <complex.h> from all BLAS/LAPACK files"""

import os
from pathlib import Path

PROJECT_ROOT = Path("c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference")
SRC_BASE = PROJECT_ROOT / "src"

def remove_complex_h_include(file_path):
    """Remove #include <complex.h> from a file"""
    with open(file_path, 'r', encoding='utf-8') as f:
        lines = f.readlines()
    
    # Filter out lines that include <complex.h>
    new_lines = [line for line in lines if not ('#include <complex.h>' in line or '#include <complex.h>' in line)]
    
    # Check if anything changed
    if len(new_lines) != len(lines):
        with open(file_path, 'w', encoding='utf-8') as f:
            f.writelines(new_lines)
        return True
    return False

def main():
    fixed = 0
    total = 0
    
    # Process all C files in blas and lapack
    for c_file in SRC_BASE.glob("**/*.c"):
        total += 1
        if remove_complex_h_include(c_file):
            fixed += 1
            print(f"[FIXED] {c_file.relative_to(PROJECT_ROOT)}")
    
    print(f"\n[SUMMARY] Fixed {fixed} files out of {total} total C files")

if __name__ == '__main__':
    main()

