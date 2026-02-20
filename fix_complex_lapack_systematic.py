#!/usr/bin/env python3
"""
Systematic fix for all complex-precision LAPACK files:
- Replace #include <complex.h> with #include "../../../include/complex_math_builtins.h"
- Ensure #include <math.h> is present
- Handle relative path depth based on file location
"""

import os
import re
from pathlib import Path

PROJECT_ROOT = Path("c:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference")
LAPACK_BASE = PROJECT_ROOT / "src/lapack"

def get_correct_include_path(file_path):
    """Calculate relative path to complex_math_builtins.h based on file depth"""
    # Example:
    # src/lapack/drivers/clange_ref.c -> ../../../include/complex_math_builtins.h
    # src/lapack/computational/cgeqrf_ref.c -> ../../../include/complex_math_builtins.h
    # src/lapack/auxiliary/clange_ref.c -> ../../../include/complex_math_builtins.h
    return '../../../include/complex_math_builtins.h'

def fix_file(file_path):
    """Fix a single file"""
    with open(file_path, 'r', encoding='utf-8') as f:
        content = f.read()
    
    original_content = content
    
    # Replace #include <complex.h> with our custom header
    content = re.sub(r'#include\s*<complex\.h>', 
                     f'#include "{get_correct_include_path(file_path)}"', 
                     content)
    
    # Ensure #include <math.h> is present (check first few lines)
    lines = content.split('\n')
    has_math_h = any('#include <math.h>' in line for line in lines[:20])
    
    if not has_math_h:
        # Find insertion point (after other includes)
        insert_pos = 0
        for i, line in enumerate(lines[:10]):
            if line.startswith('#include'):
                insert_pos = i + 1
        
        # Insert #include <math.h> after last include
        if insert_pos > 0:
            lines.insert(insert_pos, '#include <math.h>')
            content = '\n'.join(lines)
    
    # Write back if changed
    if content != original_content:
        with open(file_path, 'w', encoding='utf-8') as f:
            f.write(content)
        return True
    return False

def main():
    """Process all complex LAPACK files"""
    complex_patterns = [
        'c*_ref.c',      # Single precision complex (drivers)
        'c*.c',          # Single precision complex (non-ref)
        'z*_ref.c',      # Double precision complex (drivers)
        'z*.c',          # Double precision complex (non-ref)
    ]
    
    fixed_count = 0
    total_count = 0
    
    # Scan all LAPACK subdirectories
    for subdir in ['drivers', 'computational', 'auxiliary', 'eigenvalue', 'decomposition']:
        lapack_dir = LAPACK_BASE / subdir
        if not lapack_dir.exists():
            continue
        
        # Find matching files
        for pattern in complex_patterns:
            for file_path in lapack_dir.glob(pattern):
                # Skip real-precision files
                if any(f in file_path.name for f in ['saxpy', 'daxpy', 'sxyz', 'sgemm', 'dgemm', 
                                                       'sasum', 'dasum', 'snrm2', 'dnrm2',
                                                       'srot', 'drot', 'sscal', 'dscal']):
                    continue
                
                total_count += 1
                if fix_file(file_path):
                    fixed_count += 1
                    print(f"[FIXED] {file_path.relative_to(PROJECT_ROOT)}")
                else:
                    # Still check for our header
                    with open(file_path, 'r') as f:
                        content = f.read()
                    if 'complex_math_builtins.h' in content:
                        print(f"[OK] Already fixed: {file_path.relative_to(PROJECT_ROOT)}")
                    else:
                        print(f"[SKIP] Not complex: {file_path.relative_to(PROJECT_ROOT)}")
    
    print(f"\n[SUMMARY] Fixed {fixed_count} files (scanned {total_count} total)")

if __name__ == '__main__':
    main()
