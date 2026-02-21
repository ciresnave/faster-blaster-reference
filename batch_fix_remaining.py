#!/usr/bin/env python3
"""Batch fix remaining auxiliary file corruption issues."""

import os
import re
from pathlib import Path

def fix_windows_sdk_cabs(content, filepath):
    """Fix Windows SDK cabs/conj incompatibility by ensuring blas_complex.h is included first."""
    # Check if file uses cabs or conj
    if 'cabs(' not in content and 'conj(' not in content:
        return content
    
    # Check if it includes complex.h directly
    if '#include <complex.h>' in content or '#include<complex.h>' in content:
        # Remove direct complex.h include
        content = re.sub(r'#include\s*[<"]complex\.h[>"]', '', content)
    
    # Ensure blas_complex.h is included at the top
    if 'blas_complex.h' not in content:
        lines = content.split('\n')
        # Find first include or first non-comment line
        insert_pos = 0
        for i, line in enumerate(lines):
            if line.strip().startswith('#include'):
                insert_pos = i
                break
            elif line.strip() and not line.strip().startswith('/*') and not line.strip().startswith('//'):
                insert_pos = i
                break
        lines.insert(insert_pos, '#include "blas_complex.h"')
        content = '\n'.join(lines)
    
    print(f"  Fixed Windows SDK cabs/conj in {filepath.name}")
    return content

def fix_missing_braces(content, filepath):
    """Fix missing closing braces."""
    # Count braces
    open_braces = content.count('{')
    close_braces = content.count('}')
    
    if open_braces > close_braces:
        missing = open_braces - close_braces
        content = content.rstrip() + '\n' + ('}\n' * missing)
        print(f"  Fixed {missing} missing closing brace(s) in {filepath.name}")
    
    return content

def fix_lapack_aux_corruption(content, filepath):
    """Fix LAPACK_AUX attribute placement and signature corruption."""
    
    # Pattern 1: "void\nLAPACK_AUX\nfuncname" - should be "LAPACK_AUX\nvoid funcname"
    content = re.sub(
        r'/\*.*?\*/\s*void\s*\n\s*LAPACK_AUX\s*\n',
        lambda m: m.group(0).replace('void\n', '').replace('LAPACK_AUX\n', 'LAPACK_AUX\nvoid '),
        content,
        flags=re.DOTALL
    )
    
    # Pattern 2: Function signature split across lines with parameters mixed with keywords
    # Example: "void funcname_(int *a, int\n*b, char *c)"
    content = re.sub(r'(\w+\*\w+)\s*\n\s*(\w+\s*\*)', r'\1, \2', content)
    
    # Pattern 3: Clean up any remaining backslash continuations in function signatures
    content = re.sub(r'\\\s*\n\s*', ' ', content)
    
    # Pattern 4: Fix "LAPACK_AUX" appearing in wrong places (like after parameters)
    lines = content.split('\n')
    fixed_lines = []
    in_function_sig = False
    
    for i, line in enumerate(lines):
        # Check if this is a function signature line
        if re.search(r'\w+_\s*\(', line):
            in_function_sig = True
        
        # If we're in a function signature and see LAPACK_AUX, move it before the function
        if in_function_sig and 'LAPACK_AUX' in line and not line.strip().startswith('LAPACK_AUX'):
            line = line.replace('LAPACK_AUX', '').strip()
            if i > 0 and not fixed_lines[-1].strip().startswith('LAPACK_AUX'):
                fixed_lines.insert(-1, 'LAPACK_AUX')
        
        if in_function_sig and '{' in line:
            in_function_sig = False
        
        fixed_lines.append(line)
    
    new_content = '\n'.join(fixed_lines)
    if new_content != content:
        print(f"  Fixed LAPACK_AUX corruption in {filepath.name}")
        return new_content
    
    return content

def fix_broken_includes(content, filepath):
    """Fix broken include statements with backslash continuations."""
    original = content
    
    # Pattern: #include<   \ LAPACK_AUX math.h>
    content = re.sub(r'#include<\s*\\\s*\n\s*(?:LAPACK_AUX\s*)?([\w\.]+)>', r'#include <\1>', content)
    
    # Pattern: #include<math.h> void   \ LAPACK_AUX
    content = re.sub(r'#include<([\w\.]+)>\s*void\s*\\\s*\n\s*LAPACK_AUX', r'#include <\1>\n\nLAPACK_AUX\nvoid', content)
    
    if content != original:
        print(f"  Fixed broken includes in {filepath.name}")
    
    return content

def fix_function_signature_split(content, filepath):
    """Fix function signatures split incorrectly across lines."""
    original = content
    
    # Pattern: Function declaration with parameters on wrong lines
    # Example: "void funcname_(char *a, int *b,\nchar *c, int *d)"
    lines = content.split('\n')
    fixed_lines = []
    i = 0
    
    while i < len(lines):
        line = lines[i]
        
        # If line ends with comma and next line doesn't start with proper indentation or type
        if line.rstrip().endswith(',') and i + 1 < len(lines):
            next_line = lines[i + 1].lstrip()
            # Check if next line looks like it should be part of the parameter list
            if next_line and not next_line.startswith('//') and not next_line.startswith('/*'):
                # Merge lines
                line = line.rstrip() + ' ' + next_line
                i += 1
        
        fixed_lines.append(line)
        i += 1
    
    content = '\n'.join(fixed_lines)
    
    if content != original:
        print(f"  Fixed function signature splits in {filepath.name}")
    
    return content

def process_file(filepath):
    """Process a single file with all fixes."""
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            content = f.read()
        
        original_content = content
        
        # Apply fixes in order
        content = fix_broken_includes(content, filepath)
        content = fix_lapack_aux_corruption(content, filepath)
        content = fix_function_signature_split(content, filepath)
        content = fix_windows_sdk_cabs(content, filepath)
        content = fix_missing_braces(content, filepath)
        
        # Write back if changed
        if content != original_content:
            with open(filepath, 'w', encoding='utf-8') as f:
                f.write(content)
            return True
        
        return False
    
    except Exception as e:
        print(f"  ERROR processing {filepath.name}: {e}")
        return False

def main():
    # Files with Windows SDK cabs incompatibility
    cabs_files = [
        'zlacgv', 'zlanhb', 'zlanhs', 'zlanhp', 'zlansb', 'zlansp', 'zlantr'
    ]
    
    # Files with missing closing braces
    brace_files = [
        'zmlm', 'zpivot', 'zlaset', 'zsyrkx', 'ztbcon', 'zpertb', 
        'zlaswp', 'zlancb', 'zlanbs', 'zsyr2kx'
    ]
    
    # Files with LAPACK_AUX/signature corruption
    signature_files = [
        'zrcond', 'zsymmx', 'ztbmv2', 'ztpmv2'
    ]
    
    all_files = set(cabs_files + brace_files + signature_files)
    
    auxiliary_dir = Path('src/lapack/auxiliary')
    
    if not auxiliary_dir.exists():
        print(f"Error: Directory {auxiliary_dir} not found")
        return 1
    
    print(f"Processing {len(all_files)} files...")
    print()
    
    fixed_count = 0
    for filename in sorted(all_files):
        filepath = auxiliary_dir / f"{filename}.c"
        if filepath.exists():
            print(f"Processing {filename}.c...")
            if process_file(filepath):
                fixed_count += 1
        else:
            print(f"  WARNING: {filename}.c not found")
    
    print()
    print(f"Fixed {fixed_count} out of {len(all_files)} files")
    print()
    print("Next steps:")
    print("1. cd build")
    print("2. cmake --build .")
    print("3. Check for remaining errors")
    
    return 0

if __name__ == '__main__':
    exit(main())

