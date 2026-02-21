#!/usr/bin/env python3
"""
Fix remaining dereferences in converted L3 files - specifically *transa, *trans, etc.
"""

import re
from pathlib import Path

base_dir = Path(r"c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\blas\level3")

files_to_fix = ["ctrmm", "ztrmm", "ctrsm", "ztrsm", "cherk", "zherk", "cher2k", "zher2k", "csyrk", "zsyrk", "csyr2k", "zsyr2k"]

for filename in files_to_fix:
    filepath = base_dir / f"{filename}.c"
    
    if not filepath.exists():
        continue
    
    with open(filepath, 'r', encoding='utf-8') as f:
        content = f.read()
    
    # Fix remaining *param dereferencing
    # This is more aggressive - just remove ALL *param dereferences
    # But be careful with array pointers (a, b, c, A, B, C)
    
    # First, let's identify all remaining * dereferences by looking for specific patterns
    # Pattern: *trans, *transa, *transb, *uplo, *side, *diag
    params_to_fix = ['trans', 'transa', 'transb', 'uplo', 'side', 'diag']
    
    for param in params_to_fix:
        # Replace *param with param (being careful about context)
        content = re.sub(rf"\*{param}\b", param, content)
    
    with open(filepath, 'w', encoding='utf-8') as f:
        f.write(content)
    
    print(f"✅ Fixed {filename}.c - removed remaining pointer dereferences")

print("\n✅ All pointer dereferences fixed!")

