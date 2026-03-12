"""
fix_cleared_stubs_v2.py

For each missing symbol, find its definition in the excluded source file,
then append it to the corresponding cleared stub .c file in drivers/.
"""
import os
import re

BASE = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
DRIVERS = os.path.join(BASE, "src", "lapack", "drivers")

# Map: symbol -> source file (containing the excluded implementation)
SYMBOL_SOURCES = {
    'cgbsvx_':  'gbsvx_ref.c',
    'cgtsv_':   'gbsvx_ref.c',
    'cgtsvx_':  'gbsvx_ref.c',
    'cheevr_':  'syev_ref.c',
    'chesv_':   'sysv_ref.c',
    'chesvxx_': 'extra_precise_stubs.c',
    'cgesvxx_': 'extra_precise_stubs.c',
    'cposvxx_': 'extra_precise_stubs.c',
    'csysvxx_': 'extra_precise_stubs.c',
    'dgesvxx_': 'extra_precise_stubs.c',
    # All others come from missing_stubs.c
    'cgeesx_':  'missing_stubs.c',
    'cgelsd_':  'missing_stubs.c',
    'cgges_':   'missing_stubs.c',
    'cggesx_':  'missing_stubs.c',
    'cggev_':   'missing_stubs.c',
    'cggevx_':  'missing_stubs.c',
    'cggglm_':  'missing_stubs.c',
    'cgglse_':  'missing_stubs.c',
    'cggsvd3_': 'missing_stubs.c',
    'cpbsvx_':  'missing_stubs.c',
    'cppsvx_':  'missing_stubs.c',
}

def extract_function(content, func_name):
    """Extract a complete function definition from file content."""
    # Function may start with: FBR_EXPORT void func_( or LAPACK... FBR_EXPORT void func_(
    # Find the line that def starts
    lines = content.split('\n')
    start_idx = None
    for i, line in enumerate(lines):
        # Match function definition line containing func_name followed by (
        if re.search(r'\b' + re.escape(func_name) + r'\s*\(', line):
            # Walk back to find the start of the declaration (could include LAPACK_KERNEL)
            start_i = i
            # Go back while previous lines are part of the declaration
            while start_i > 0:
                prev = lines[start_i - 1].strip()
                if (prev.startswith('FBR_EXPORT') or prev.startswith('LAPACK_') or
                    prev.startswith('/*') or prev.startswith('*') or
                    (prev and not prev.endswith(';') and not prev.endswith('}') and 
                     not prev.endswith('{') and not (len(prev) > 0 and prev[0] == '#'))):
                    start_i -= 1
                else:
                    break
            # If previous line is a comment, include it
            if start_i > 0 and (lines[start_i - 1].strip().startswith('/*') or
                                  lines[start_i - 1].strip().startswith('*')):
                start_i -= 1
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
            file_cache[filename] = ''
    return file_cache[filename]

fixed = 0
errors = []

for symbol, source_file in SYMBOL_SOURCES.items():
    source_content = load_file(source_file)
    if not source_content:
        errors.append(f"Source file not found: {source_file}")
        continue
    
    # Extract the function
    func_def = extract_function(source_content, symbol)
    if not func_def:
        errors.append(f"Function not found: {symbol} in {source_file}")
        continue
    
    # Determine target stub file name
    # symbol like cgbsvx_ -> cgbsvx.c
    stub_name = symbol.rstrip('_') + '.c'
    stub_path = os.path.join(DRIVERS, stub_name)
    
    if not os.path.exists(stub_path):
        errors.append(f"Target stub file not found: {stub_name}")
        continue
    
    # Read current stub content
    stub_content = open(stub_path, encoding='utf-8', errors='replace').read()
    
    # Check if function already defined
    if re.search(r'\b' + re.escape(symbol) + r'\s*\(', stub_content):
        print(f"  SKIP {stub_name}: already has {symbol}")
        continue
    
    # Ensure FBR_EXPORT is available
    needs_include = ('fbr_export.h' not in stub_content and 
                     'blas_reference.h' not in stub_content and
                     'blas_attributes.h' not in stub_content)
    
    if needs_include and 'FBR_EXPORT' in func_def:
        # Add include at top
        stub_content = '#include <fbr_export.h>\n' + stub_content
    
    # Also need complex_math_builtins.h if the function uses _Complex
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
    
    print(f"  Restored: {stub_name} <- {symbol} from {source_file}")
    fixed += 1

print(f"\nRestored {fixed} functions")
if errors:
    print("\nErrors:")
    for e in errors:
        print(f"  {e}")
