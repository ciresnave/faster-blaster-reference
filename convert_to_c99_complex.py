#!/usr/bin/env python3
"""
Convert struct-based .real/.imag member access to C99 complex.h functions.

This handles:
  - Reading: x.real -> creal(x), x.imag -> cimag(x)
  - Array access: a[i].real, a[i].imag
  - Assignments: z.real = x; -> z = x + I*cimag(z);
"""

import re
import sys
from pathlib import Path

def convert_complex_access(content):
    """Convert .real and .imag access throughout the file."""
    
    # Determine if this file is for float or double based on function names
    is_float = ('float' in content or 'ccher' in content or 'c' in content[:100]) and not 'zcher' in content
    is_double = 'double' in content or 'zcher' in content or content[0:20].count('double') > 0
    
    # Try to detect from function signatures
    func_sig_match = re.search(r'void\s+([a-z])(\w+)_', content)
    if func_sig_match:
        prefix = func_sig_match.group(1)
        if prefix in ['c', 's']:  # c = complex float, s = single float
            is_float = True
            is_double = False
        elif prefix in ['z', 'd']:  # z = complex double, d = double
            is_float = False
            is_double = True
    
    # Choose the right complex functions
    real_func = 'crealf' if is_float else 'creal'
    imag_func = 'cimagf' if is_float else 'cimag'
    
    lines = content.split('\n')
    result = []
    
    for line in lines:
        # Skip comment-only lines
        if line.strip().startswith('//') or line.strip().startswith('/*'):
            result.append(line)
            continue
        
        # First handle assignments (order matters!)
        # Pattern: array[expr].real = value
        line = re.sub(
            r'(\w+\[[^\]]+\])\.real\s*=\s*([^;]+);',
            rf'\1 = \2 + I*{imag_func}(\1);',
            line
        )
        line = re.sub(
            r'(\w+\[[^\]]+\])\.imag\s*=\s*([^;]+);',
            rf'\1 = {real_func}(\1) + I*(\2);',
            line
        )
        
        # Pattern: array[expr].real += value
        line = re.sub(
            r'(\w+\[[^\]]+\])\.real\s*\+=\s*([^;]+);',
            rf'\1 = {real_func}(\1) + \2 + I*{imag_func}(\1);',
            line
        )
        line = re.sub(
            r'(\w+\[[^\]]+\])\.imag\s*\+=\s*([^;]+);',
            rf'\1 = {real_func}(\1) + I*({imag_func}(\1) + \2);',
            line
        )
        
        # Pattern: var.real = value (not array indexing)
        line = re.sub(
            r'(\w+)\.real\s*=\s*([^;]+);',
            rf'\1 = \2 + I*{imag_func}(\1);',
            line
        )
        line = re.sub(
            r'(\w+)\.imag\s*=\s*([^;]+);',
            rf'\1 = {real_func}(\1) + I*(\2);',
            line
        )
        
        # Pattern: var.real += value
        line = re.sub(
            r'(\w+)\.real\s*\+=\s*([^;]+);',
            rf'\1 = {real_func}(\1) + \2 + I*{imag_func}(\1);',
            line
        )
        line = re.sub(
            r'(\w+)\.imag\s*\+=\s*([^;]+);',
            rf'\1 = {real_func}(\1) + I*({imag_func}(\1) + \2);',
            line
        )
        
        # Then handle reads  
        # Array access: a[i].real or a[i + j*lda].real
        line = re.sub(r'(\w+\[[^\]]+\])\.real(?!\s*=)', lambda m: f'{real_func}({m.group(1)})', line)
        line = re.sub(r'(\w+\[[^\]]+\])\.imag(?!\s*=)', lambda m: f'{imag_func}({m.group(1)})', line)
        
        # Simple var.real/var.imag (but not in assignment context)
        line = re.sub(r'(\w+)\.real(?!\s*=|\s*\+=)', lambda m: f'{real_func}({m.group(1)})', line)
        line = re.sub(r'(\w+)\.imag(?!\s*=|\s*\+=)', lambda m: f'{imag_func}({m.group(1)})', line)
        
        result.append(line)
    
    return '\n'.join(result)

def process_file(filepath):
    """Process a single file."""
    content = filepath.read_text()
    original = content
    
    # Convert member access
    content = convert_complex_access(content)
    
    # Write back if changed
    if content != original:
        filepath.write_text(content)
        print(f"✓ Updated: {filepath.name}")
        return True
    else:
        print(f"  No changes: {filepath.name}")
        return False

def main():
    import os
    # Use current working directory or explicit Windows path
    base_path = Path(os.getcwd())
    if 'blas-lapack-reference' not in str(base_path):
        base_path = Path('c:\\Users\\cires\\OneDrive\\Documents\\projects\\blas-lapack-reference')
    
    comp_path = base_path / 'src\\lapack\\computational'
    
    # Files to process
    files_to_process = [
        'ccher1.c', 'ccher2.c', 'cgebrd.c', 'cgees.c', 'cgeev.c', 'cgeqrf.c',
        'cgetri.c', 'cgivnm.c', 'chetrd.c', 'chqr.c', 'chqr2.c', 'chseqr.c',
        'ckry.c', 'clahqr.c', 'clll.c', 'clu1up.c', 'cmatexp.c', 'cmatpow.c',
        'corgbr.c', 'corghr.c', 'cormqr.c', 'cpmd.c', 'cpoevd.c', 'cpotri.c',
        'cpotrs.c', 'ctrtri.c', 'ctrtrs.c', 'cunmbr.c', 'cunmhr.c', 'zpoevd.c',
        'zunmbr.c'
    ]
    
    updated = 0
    for filename in files_to_process:
        filepath = comp_path / filename
        if filepath.exists():
            if process_file(filepath):
                updated += 1
        else:
            print(f"  File not found: {filename}")
    
    print(f"\nUpdated {updated}/{len(files_to_process)} files")

if __name__ == '__main__':
    main()


