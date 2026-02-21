#!/usr/bin/env python3
"""
Fix corrupted factorization files by replacing with working implementations.
These files had syntax errors from previous editing attempts.
"""

import os
import shutil
from pathlib import Path

BASE = Path(r"c:\Users\cires\OneDrive\Documents\projects\blas-lapack-reference\src")

# Map of corrupted files to their working counterparts
COPY_MAP = {
    # Double can be copied from single with type changes
    "dgeqrf.c": "sgeqrf.c",
    "dgelqf.c": "sgelqf.c",
    "dgeqlf.c": "sgeqlf.c",
    "dgerqf.c": "sgerqf.c",
}

def copy_and_convert_precision(src_file, dest_file, src_prec="float", dest_prec="double"):
    """Copy a file and convert precision"""
    with open(src_file, 'r') as f:
        content = f.read()
    
    # Replace type names
    content = content.replace(src_prec, dest_prec)
    
    # Remove const keywords to match forward declarations
    content = content.replace("const int *", "int *")
    content = content.replace("const double *", "double *")
    content = content.replace("const float *", "float *")
    content = content.replace("const char *", "char *")
    
    # Replace function names (s -> d prefix)
    if src_prec == "float" and dest_prec == "double":
        # Replace single precision functions with double precision
        content = content.replace("sqrtf", "sqrt")
        content = content.replace("fabsf", "fabs")
        
        # Replace function names in comments
        content = content.replace("/* sge", "/* dge")
        content = content.replace("sgeqrf", "dgeqrf")
        content = content.replace("sgelqf", "dgelqf")
        content = content.replace("sgeqlf", "dgeqlf")
        content = content.replace("sgerqf", "dgerqf")
        
        # Replace literal float suffixes
        content = content.replace("0.0f", "0.0")
        content = content.replace("1.0f", "1.0")
        content = content.replace("2.0f", "2.0")
    
    with open(dest_file, 'w') as f:
        f.write(content)

def main():
    """Fix corrupted files"""
    comp_dir = BASE / "lapack" / "computational"
    
    fixed = []
    
    for dest_name, src_name in COPY_MAP.items():
        src_path = comp_dir / src_name
        dest_path = comp_dir / dest_name
        
        if not src_path.exists():
            print(f"Warning: Source {src_name} not found")
            continue
        
        # Back up if destination exists
        if dest_path.exists():
            backup = dest_path.with_suffix('.c.bak')
            shutil.copy(dest_path, backup)
        
        # Copy and convert
        copy_and_convert_precision(src_path, dest_path)
        fixed.append(dest_name)
        print(f"Fixed {dest_name} from {src_name}")
    
    print(f"\nFixed {len(fixed)} files")

if __name__ == '__main__':
    main()

