#!/usr/bin/env python3
"""
Convert L3 complex operation files from Fortran-style (_) to C-style (_ref) functions.
Handles: HERK, HER2K, SYMM, SYRK, SYR2K, TRMM, TRSM (for both C and Z precision)
"""

import re
import os
from pathlib import Path

base_dir = Path(r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\blas\level3")

# Define the files by operation and precision
operations = {
    "cherk": ("float_complex", "alpha, const float_complex *a, int lda, float beta"),
    "zherk": ("double_complex", "alpha, const double_complex *a, int lda, double beta"),
    "cher2k": ("float_complex", "alpha, const float_complex *a, int lda, const float_complex *b, int ldb, float beta"),
    "zher2k": ("double_complex", "alpha, const double_complex *a, int lda, const double_complex *b, int ldb, double beta"),
    "csymm": ("float_complex", "alpha, const float_complex *a, int lda, const float_complex *b, int ldb, float_complex beta"),
    "zsymm": ("double_complex", "alpha, const double_complex *a, int lda, const double_complex *b, int ldb, double_complex beta"),
    "csyrk": ("float_complex", "alpha, const float_complex *a, int lda, float_complex beta"),
    "zsyrk": ("double_complex", "alpha, const double_complex *a, int lda, double_complex beta"),
    "csyr2k": ("float_complex", "alpha, const float_complex *a, int lda, const float_complex *b, int ldb, float_complex beta"),
    "zsyr2k": ("double_complex", "alpha, const double_complex *a, int lda, const double_complex *b, int ldb, double_complex beta"),
    "ctrmm": ("float_complex", "alpha, const float_complex *a, int lda, float_complex *b, int ldb"),
    "ztrmm": ("double_complex", "alpha, const double_complex *a, int lda, double_complex *b, int ldb"),
    "ctrsm": ("float_complex", "alpha, const float_complex *a, int lda, float_complex *b, int ldb"),
    "ztrsm": ("double_complex", "alpha, const double_complex *a, int lda, double_complex *b, int ldb"),
}

def convert_file(filename, func_name):
    """Convert a single file from Fortran to C style."""
    filepath = base_dir / f"{filename}.c"
    if not filepath.exists():
        print(f"⚠️  {filename}.c not found")
        return False
    
    with open(filepath, 'r',encoding='utf-8') as f:
        content = f.read()
    
    # Skip if already converted (has _ref)
    if f"{func_name}_ref(" in content:
        print(f"✅ {filename}.c already converted")
        return True
    
    # Replace function name: func_() → func_ref(
    content = re.sub(
        rf"void {func_name}_\(",
        f"void {func_name}_ref(",
        content
    )
    
    # Replace const char *param → char param (dereference in body)
    content = re.sub(r"const char \*(\w+),", r"char \1,", content)
    
    # Replace const int *param → int param
    content = re.sub(r"const int \*(\w+),", r"int \1,", content)
    
    # Replace trailing const int *ldc → int ldc
    content = re.sub(r"const int \*ldc\)", r"int ldc)", content)
    
    # Replace *param dereferences in comparisons and assignments
    content = re.sub(r"\*(\w+) ==", r"\1 ==", content)  # *x == y → x == y
    content = re.sub(r"\*(\w+) !=", r"\1 !=", content)  # *x != y → x != y
    content = re.sub(r"(\(|\[) \*(\w+)", r"\1\2", content)  # ( *x → ( x, [ *x → [ x
    content = re.sub(r"= \*(\w+)", r"= \1", content)  # = *x → = x
    content = re.sub(r"\* \*(\w+)", r"* \1", content)  # * *x → * x
    
    # Replace indexed array dereferences *lda → lda, etc.
    content = re.sub(r"\(\*(\w+)\)", r"(\1)", content)  # (*lda) → (lda), (*ldb) → (ldb), etc.
    
    with open(filepath, 'w', encoding='utf-8') as f:
        f.write(content)
    
    print(f"✅ Converted {filename}.c → {func_name}_ref()")
    return True

# Convert all files
print("Converting L3 Complex Operations to _ref format...\n")
for filename, (precision, _) in operations.items():
    # Extract function base name (remove c/z prefix to get root)
    if filename.startswith("c"):
        root = filename[1:]  # e.g., "cherk" → "herk"
        func_name = filename  # Keep "cherk"
    else:  # starts with z
        root = filename[1:]  # e.g., "zherk" → "herk"
        func_name = filename  # Keep "zherk"
    
    convert_file(filename, func_name)

print("\n✅ All conversions complete!")

