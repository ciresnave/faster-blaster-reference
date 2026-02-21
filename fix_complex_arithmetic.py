#!/usr/bin/env python3
"""
Fix complex arithmetic in computational files.
This script properly handles complex number conversions without breaking array subscripts.
"""

import os
import re
from pathlib import Path

def fix_complex_file(content):
    """
    Fix complex number arithmetic in a single file.
    Properly convert .real/.imag access and conjugate operations.
    """
    
    lines = content.split('\n')
    fixed_lines = []
    
    for line in lines:
        # Skip empty lines and comments
        if not line.strip() or line.strip().startswith('//'):
            fixed_lines.append(line)
            continue
        
        # Fix .real and .imag member access
        # Pattern: varname.real -> (__real__ varname)
        # Pattern: varname.imag -> (__imag__ varname)
        
        # This regex finds patterns like a.real or a.imag
        line = re.sub(r'(\w+)\.real\b', r'(__real__ \1)', line)
        line = re.sub(r'(\w+)\.imag\b', r'(__imag__ \1)', line)
        
        # Fix conjf/conj calls - but not already converted ones
        # conjf(expr) -> ((__real__ expr) - 1.0if*(__imag__ expr))
        # but need to be careful with nested parentheses
        
        # For simple variable names first
        line = re.sub(r'conjf\(\s*(\w+)\s*\)', r'((__real__ \1) - 1.0if*(__imag__ \1))', line)
        line = re.sub(r'conj\(\s*(\w+)\s*\)', r'((__real__ \1) - 1.0i*(__imag__ \1))', line)
        
        fixed_lines.append(line)
    
    return '\n'.join(fixed_lines)

def process_directory(dirpath):
    """Process all .c files in a directory."""
    comp_dir = Path(dirpath)
    
    if not comp_dir.exists():
        print(f"Directory {dirpath} does not exist")
        return 0
    
    c_files = list(comp_dir.glob('*.c'))
    print(f"Found {len(c_files)} .c files")
    
    processed = 0
    for c_file in c_files:
        try:
            content = c_file.read_text(encoding='utf-8', errors='ignore')
            fixed = fix_complex_file(content)
            
            if fixed != content:
                c_file.write_text(fixed, encoding='utf-8')
                print(f"Fixed: {c_file.name}")
                processed += 1
        except Exception as e:
            print(f"Error processing {c_file.name}: {e}")
    
    return processed

if __name__ == '__main__':
    comp_dir = r'c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src\lapack\computational'
    
    print(f"Processing files in {comp_dir}")
    count = process_directory(comp_dir)
    print(f"\nProcessed {count} files")

