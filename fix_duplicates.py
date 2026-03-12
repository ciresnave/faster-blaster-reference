"""
fix_duplicates.py

For each duplicate symbol reported by LLD, find the drivers/*.c file
where we added a function, and revert it to a cleared stub (remove the function body).
The aux/computational version already exports the symbol.
"""
import os
import re

BASE = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference"
DRIVERS = os.path.join(BASE, "src", "lapack", "drivers")

# The 17 duplicate symbols reported by LLD
DUPLICATE_SYMBOLS = [
    'dgbsvx_', 'dgelsd_', 'dgelss_', 'dgesdd_', 'dggesx_', 'dgtsvx_', 'dsygv_',
    'sgbsvx_', 'sgelsd_', 'sgelss_', 'sgesdd_', 'sggesx_', 'sgtsv_', 'sgtsvx_', 'ssygv_',
    'zgels_', 'zgelss_',
]

def find_function_in_file(content, func_name):
    """Find start and end line index of the function body."""
    lines = content.split('\n')
    start_idx = None
    for i, line in enumerate(lines):
        if re.search(r'\b' + re.escape(func_name) + r'\s*\(', line) and '//' not in line and '/*' not in line and 'extern' not in line:
            # Walk back to include preceding comment or attribute lines
            start_i = i
            while start_i > 0:
                prev = lines[start_i - 1].strip()
                if (prev.startswith('/*') or prev.startswith('*') or prev.startswith('//')
                    or prev.startswith('LAPACK_') or prev.startswith('BLAS_LAPACK')
                    or prev.startswith('FBR_EXPORT') or prev.startswith('#include')):
                    start_i -= 1
                else:
                    break
            start_idx = start_i
            break
    
    if start_idx is None:
        return None, None
    
    # Find end of function body
    depth = 0
    found_open = False
    end_idx = start_idx
    for i in range(start_idx, len(lines)):
        depth += lines[i].count('{') - lines[i].count('}')
        if '{' in lines[i]:
            found_open = True
        if found_open and depth == 0:
            end_idx = i
            break
    
    return start_idx, end_idx

reverted = 0
for symbol in DUPLICATE_SYMBOLS:
    stub_name = symbol.rstrip('_') + '.c'
    stub_path = os.path.join(DRIVERS, stub_name)
    
    if not os.path.exists(stub_path):
        print(f"  SKIP {stub_name}: no drivers file")
        continue
    
    content = open(stub_path, encoding='utf-8', errors='replace').read()
    lines = content.split('\n')
    
    # Check if there's a function definition in this file
    start_idx, end_idx = find_function_in_file(content, symbol)
    if start_idx is None:
        print(f"  SKIP {stub_name}: no function found")
        continue
    
    # Remove the function definition (from start_idx to end_idx inclusive)
    new_lines = lines[:start_idx] + lines[end_idx + 1:]
    
    # Clean up trailing blank lines but keep the header comment
    new_content = '\n'.join(new_lines).rstrip() + '\n'
    
    with open(stub_path, 'w', encoding='utf-8') as f:
        f.write(new_content)
    
    print(f"  Reverted: {stub_name}")
    reverted += 1

print(f"\nReverted {reverted} files")
