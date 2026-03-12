"""
fix_cleared_stubs_v3.py - Second pass for d/s/z variants

For each missing symbol (especially d-variants), find its definition
in the excluded source file, then append it to the corresponding
cleared stub .c file in drivers/.
"""
import os
import re

BASE = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
DRIVERS = os.path.join(BASE, "src", "lapack", "drivers")

# All symbols from missing_stubs.c (d variants that still fail, plus any others)
SYMBOL_SOURCES = {
    # These failed
    'dgges_':   'missing_stubs.c',
    'dggglm_':  'missing_stubs.c',
    'dgglse_':  'missing_stubs.c',
    'dpbsvx_':  'missing_stubs.c',
    'dppsvx_':  'missing_stubs.c',
    'dsbevd_':  'missing_stubs.c',
    'dsbevx_':  'missing_stubs.c',
    'dsygvd_':  'missing_stubs.c',
    'dsygvx_':  'missing_stubs.c',
    'dsysvx_':  'sysv_ref.c',
    # extra_precise (no cleared stub files - handled separately below)
    # Also check s_ and z_ variants proactively
    'sgges_':   'missing_stubs.c',
    'sggglm_':  'missing_stubs.c',
    'sgglse_':  'missing_stubs.c',
    'spbsvx_':  'missing_stubs.c',
    'sppsvx_':  'missing_stubs.c',
    'ssbevd_':  'missing_stubs.c',
    'ssbevx_':  'missing_stubs.c',
    'ssygvd_':  'missing_stubs.c',
    'ssygvx_':  'missing_stubs.c',
    'sgelsd_':  'missing_stubs.c',
    'dgelsd_':  'missing_stubs.c',
    'sgesdd_':  'missing_stubs.c',
    'dgesdd_':  'missing_stubs.c',
    'ssygv_':   'missing_stubs.c',
    'dsygv_':   'missing_stubs.c',
    'sggesx_':  'missing_stubs.c',
    'dggesx_':  'missing_stubs.c',
    'ssysv_':   'missing_stubs.c',
    'dsysv_':   'missing_stubs.c',
    'sgels_':   'missing_stubs.c',
    'dgels_':   'missing_stubs.c',
    'sgelss_':  'missing_stubs.c',
    'dgelss_':  'missing_stubs.c',
    'sgeesx_':  'missing_stubs.c',
    'dgeesx_':  'missing_stubs.c',
    # Also z variants
    'zgges_':   'missing_stubs.c',
    'zggglm_':  'missing_stubs.c',
    'zgglse_':  'missing_stubs.c',
    'zpbsvx_':  'missing_stubs.c',
    'zppsvx_':  'missing_stubs.c',
    'zgelsd_':  'missing_stubs.c',
    'zgesdd_':   'missing_stubs.c',  # might not exist
    'zsysv_':   'missing_stubs.c',
    'zgels_':   'missing_stubs.c',
    'zgelss_':  'missing_stubs.c',
    'zgeesx_':  'missing_stubs.c',
    'zggesx_':  'missing_stubs.c',
    'zggev_':   'missing_stubs.c',
    'zggevx_':  'missing_stubs.c',
    'zggsvd3_': 'missing_stubs.c',
    # syev_ref
    'zheevr_':  'syev_ref.c',
    'sseevr_':  'syev_ref.c',   # might not exist
    # sysv_ref
    'zsysv_':   'sysv_ref.c',   # might not exist
    # gbsvx_ref
    'zgbsvx_':  'gbsvx_ref.c',
    'sgbsvx_':  'gbsvx_ref.c',
    'dgbsvx_':  'gbsvx_ref.c',
    'sgtsv_':   'gbsvx_ref.c',
    'dgsv_':    'gbsvx_ref.c',  # might not exist
    'zgtsv_':   'gbsvx_ref.c',
    'sgtsvx_':  'gbsvx_ref.c',
    'dgtsvx_':  'gbsvx_ref.c',
    'zgtsvx_':  'gbsvx_ref.c',
}

def extract_function(content, func_name):
    """Extract a complete function definition from file content."""
    lines = content.split('\n')
    start_idx = None
    for i, line in enumerate(lines):
        if re.search(r'\b' + re.escape(func_name) + r'\s*\(', line):
            # Walk back to include preceding comment
            start_i = i
            while start_i > 0:
                prev = lines[start_i - 1].strip()
                if (prev.startswith('/*') or prev.startswith('*') or
                    prev.startswith('FBR_EXPORT') or prev.startswith('LAPACK_') or
                    prev.startswith('BLAS_LAPACK')):
                    start_i -= 1
                else:
                    break
            start_idx = start_i
            break
    
    if start_idx is None:
        return None
    
    # Collect function body (track brace depth)
    func_lines = []
    depth = 0
    found_open = False
    for i in range(start_idx, len(lines)):
        func_lines.append(lines[i])
        depth += lines[i].count('{') - lines[i].count('}')
        if '{' in lines[i]:
            found_open = True
        if found_open and depth == 0:
            break
    
    return '\n'.join(func_lines)

# Cache: loaded file content
file_cache = {}

def load_file(filename):
    if filename not in file_cache:
        path = os.path.join(DRIVERS, filename)
        if os.path.exists(path):
            file_cache[filename] = open(path, encoding='utf-8', errors='replace').read()
        else:
            file_cache[filename] = None
    return file_cache[filename]

fixed = 0
errors = []

for symbol, source_file in SYMBOL_SOURCES.items():
    source_content = load_file(source_file)
    if source_content is None:
        errors.append(f"Source file not found: {source_file}")
        continue
    
    # Extract the function
    func_def = extract_function(source_content, symbol)
    if not func_def:
        # Silently skip - function not in this source (normal for proactive entries)
        continue
    
    # Fix: if func_def uses BLAS_LAPACK_DRIVER without FBR_EXPORT, add FBR_EXPORT
    if 'BLAS_LAPACK_DRIVER' in func_def and 'FBR_EXPORT' not in func_def:
        func_def = func_def.replace('BLAS_LAPACK_DRIVER', 'FBR_EXPORT')
    elif 'LAPACK_KERNEL' in func_def and 'FBR_EXPORT' not in func_def:
        func_def = func_def.replace('LAPACK_KERNEL', 'LAPACK_KERNEL FBR_EXPORT')
    
    # Determine target stub file name
    stub_name = symbol.rstrip('_') + '.c'
    stub_path = os.path.join(DRIVERS, stub_name)
    
    if not os.path.exists(stub_path):
        errors.append(f"Target stub file not found: {stub_name} (for {symbol})")
        continue
    
    # Read current stub content
    stub_content = open(stub_path, encoding='utf-8', errors='replace').read()
    
    # Check if function already defined
    if re.search(r'\b' + re.escape(symbol) + r'\s*\(', stub_content):
        # Already there
        continue
    
    # Ensure FBR_EXPORT is available (files using only BLAS_LAPACK headers may not have it)
    needs_fbr_include = ('fbr_export.h' not in stub_content and 
                          'blas_reference.h' not in stub_content and
                          'blas_attributes.h' not in stub_content)
    
    if needs_fbr_include and 'FBR_EXPORT' in func_def:
        stub_content = '#include <fbr_export.h>\n' + stub_content
    
    # Add complex header if needed
    if '_Complex' in func_def and 'complex_math_builtins.h' not in stub_content:
        if '#include <fbr_export.h>' in stub_content:
            stub_content = stub_content.replace(
                '#include <fbr_export.h>',
                '#include "../../../include/complex_math_builtins.h"\n#include <fbr_export.h>'
            )
        else:
            stub_content += '\n#include "../../../include/complex_math_builtins.h"\n'
    
    # Append function definition
    new_content = stub_content.rstrip() + '\n\n' + func_def.strip() + '\n'
    
    with open(stub_path, 'w', encoding='utf-8') as f:
        f.write(new_content)
    
    print(f"  Restored: {stub_name} <- {symbol}")
    fixed += 1

print(f"\nRestored {fixed} functions")
if errors:
    print("\nErrors (symbols with no cleared stub file):")
    for e in errors:
        print(f"  {e}")
