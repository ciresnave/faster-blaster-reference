#!/usr/bin/env python3
"""
Fix all remaining corrupted auxiliary files in batch.
"""

import re
from pathlib import Path

# List of remaining files to fix
files_to_fix = [
    "zbcon.c", "zlannb.c", "zlarnt.c", "znstb.c", 
    "zpcon.c", "zpertb.c", "zprec.c", "zptcon.c",
    "zrcond.c", "zsymmx.c", "zsyrkx.c", "ztbcon.c",
    "ztbmv2.c", "ztpcon.c", "ztrcon.c", "ztrsm_ex.c",
    "zgdmm.c", "zlahb.c"
]

aux_dir = Path("src/lapack/auxiliary")

def fix_file(filepath):
    """Fix a single corrupted file."""
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            content = f.read()
        
        # Pattern 1: /* comment */ #include< \ LAPACK_AUX math.h> void func_(
        # Fix: proper includes + LAPACK_AUX void func_(
        content = re.sub(
            r'(/\*[^*]+\*/)\s*#include<\s*\\\s*LAPACK_AUX\s+(\w+\.h)>\s*((?:#include<[^>]+>)*)\s*(\w+)\s+(\w+)_\(',
            r'\1\n#include <\2>\n#include <blas_reference.h>\nLAPACK_AUX \4 \5_(',
            content
        )
        
        # Pattern 2: #include< \ LAPACK_AUX multiple includes
        content = re.sub(
            r'#include<\s*\\\s*LAPACK_AUX\s+(\w+\.h)>\s*#include<(\w+\.h)>',
            r'#include <\1>\n#include <\2>',
            content
        )
        
        # Pattern 3: Simple broken #include< \ LAPACK_AUX math.h>
        content = re.sub(
            r'#include<\s*\\\s*LAPACK_AUX\s+(\w+\.h)>',
            r'#include <\1>',
            content
        )
        
        # Pattern 4: LAPACK_AUX on wrong line
        content = re.sub(
            r'(\w+\.h)>\s+void\s+\\?\s*LAPACK_AUX\s+(\w+)_\(',
            r'\1>\nLAPACK_AUX void \2_(',
            content
        )
        
        # Pattern 5: Fix duplicate includes after blas_reference
        lines = content.split('\n')
        new_lines = []
        includes_seen = set()
        
        for line in lines:
            if line.strip().startswith('#include'):
                if line not in includes_seen:
                    includes_seen.add(line)
                    new_lines.append(line)
            else:
                new_lines.append(line)
        
        content = '\n'.join(new_lines)
        
        # Write back
        with open(filepath, 'w', encoding='utf-8') as f:
            f.write(content)
        
        return True
        
    except Exception as e:
        print(f"Error fixing {filepath}: {e}")
        return False

# Fix all files
fixed = 0
for filename in files_to_fix:
    filepath = aux_dir / filename
    if filepath.exists():
        if fix_file(filepath):
            print(f"Fixed: {filename}")
            fixed += 1
    else:
        print(f"Not found: {filename}")

print(f"\nFixed {fixed}/{len(files_to_fix)} files")

