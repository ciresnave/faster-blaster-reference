#!/usr/bin/env python3
"""
Comprehensive converter from Fortran-style scalar pointers to C-style value parameters.
Handles: CHEMM, ZHEMM, CHERK, ZHERK, CHER2K, ZHER2K, CSYMM, ZSYMM, CSYRK, ZSYRK, CSYR2K, ZSYR2K, CTRMM, ZTRMM, CTRSM, ZTRSM
"""

import re
from pathlib import Path

base_dir = Path(r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\blas\level3")

# Files to convert: (filename, old_func_name, new_func_name)
files_to_convert = [
    ("chemm", "chemm_", "chemm_ref"),
    ("zhemm", "zhemm_", "zhemm_ref"),
    ("cherk", "cherk_", "cherk_ref"),
    ("zherk", "zherk_", "zherk_ref"),
    ("cher2k", "cher2k_", "cher2k_ref"),
    ("zher2k", "zher2k_", "zher2k_ref"),
    ("csymm", "csymm_", "csymm_ref"),
    ("zsymm", "zsymm_", "zsymm_ref"),
    ("csyrk", "csyrk_", "csyrk_ref"),
    ("zsyrk", "zsyrk_", "zsyrk_ref"),
    ("csyr2k", "csyr2k_", "csyr2k_ref"),
    ("zsyr2k", "zsyr2k_", "zsyr2k_ref"),
    ("ctrmm", "ctrmm_", "ctrmm_ref"),
    ("ztrmm", "ztrmm_", "ztrmm_ref"),
    ("ctrsm", "ctrsm_", "ctrsm_ref"),
    ("ztrsm", "ztrsm_", "ztrsm_ref"),
]

def convert_fortran_to_c(content, old_func, new_func):
    """Convert Fortran-style function to C-style _ref function."""
    
    # Step 1: Change function name from func_() to func_ref()
    # Match: void func_(
    pattern = rf"\bvoid\s+{re.escape(old_func)}\s*\("
    replacement = f"void {new_func}("
    content = re.sub(pattern, replacement, content)
    
    # Step 2: Convert parameter declarations from pointers to values/refs
    # Match patterns:
    # const char *uplo, → char uplo,
    # const int *n, → int n,
    # const float_complex *alpha, → const float_complex *alpha,  (keep ptrs for arrays)
    # float *beta, → float beta,  (this is for scalars)
    
    # Pointer scalar parameters (convert to values)
    content = re.sub(r"const\s+char\s+\*(\w+),", r"char \1,", content)
    content = re.sub(r"const\s+char\s+\*(\w+)\)", r"char \1)", content)
    content = re.sub(r"const\s+int\s+\*(\w+),", r"int \1,", content)
    content = re.sub(r"const\s+int\s+\*(\w+)\)", r"int \1)", content)
    content = re.sub(r"const\s+float\s+\*(\w+),", r"float \1,", content)
    content = re.sub(r"const\s+float\s+\*(\w+)\)", r"float \1)", content)
    content = re.sub(r"const\s+double\s+\*(\w+),", r"double \1,", content)
    content = re.sub(r"const\s+double\s+\*(\w+)\)", r"double \1)", content)
    
    # Non-const scalar pointers (also convert to values)
    content = re.sub(r"\bchar\s+\*(\w+),", r"char \1,", content)
    content = re.sub(r"\bchar\s+\*(\w+)\)", r"char \1)", content)
    content = re.sub(r"\bint\s+\*(\w+),", r"int \1,", content)
    content = re.sub(r"\bint\s+\*(\w+)\)", r"int \1)", content)
    content = re.sub(r"\bfloat\s+\*(\w+),", r"float \1,", content)
    content = re.sub(r"\bfloat\s+\*(\w+)\)", r"float \1)", content)
    content = re.sub(r"\bdouble\s+\*(\w+),", r"double \1,", content)
    content = re.sub(r"\bdouble\s+\*(\w+)\)", r"double \1)", content)
    
    # Step 3: Fix dereferences in function body
    # Replace all *param where param is now a value
    
    # Match scalar dereferencing patterns 
    # Replace patterns like:  *n → n,  *alpha → alpha,  (*n) → (n),  etc.
    
    # Pattern: indirection operator followed by variable
    # But be careful: don't convert *A or *B or *C (array pointers should NOT be dereferenced)
    # Typically scalars are: uplo, trans, side, diag, n, k, m, lda, ldb, ldc,  alpha, beta
    
    scalar_params = [
        'uplo', 'trans', 'side', 'diag', 'n', 'k', 'm',
        'lda', 'ldb', 'ldc', 'alpha', 'beta', 'lambda'
    ]
    
    for param in scalar_params:
        # Pattern 1: *param at start of expression or after operator
        content = re.sub(rf"\*{param}\b", param, content)
        # Pattern 2: (*param)
        content = re.sub(rf"\(\*{param}\)", f"({param})", content)
        # Pattern 3: \*param in array index
        content = re.sub(rf"\*({param})\)", f"\1)", content)
    
    return content

# Process all files
print("Converting L3 Complex Operations to _ref format...\n")
for filename, old_func, new_func in files_to_convert:
    filepath = base_dir / f"{filename}.c"
    
    if not filepath.exists():
        print(f"⚠️  {filename}.c not found")
        continue
    
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            content = f.read()
        
        # Skip if already converted
        if f"{new_func}(" in content:
            print(f"✅ {filename}.c already converted")
            continue
        
        # Convert
        new_content = convert_fortran_to_c(content, old_func, new_func)
        
        # Write back
        with open(filepath, 'w', encoding='utf-8') as f:
            f.write(new_content)
        
        print(f"✅ Converted {filename}.c: {old_func} → {new_func}")
        
    except Exception as e:
        print(f"❌ Error converting {filename}.c: {e}")

print("\n✅ All conversions complete!")
print("Note: Some lint warnings about imaginary constants and pointer styles are expected and safe to ignore.")

