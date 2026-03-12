"""
Fix 5: For each symbol in missing_stubs.c / extra_precise_stubs.c,
find the corresponding cleared stub .c file in drivers, and
restore the function body there.

Also handles symbols in _ref.c files that are excluded.
"""
import os
import re

BASE = os.path.dirname(os.path.abspath(__file__))
DRIVERS_DIR = os.path.join(BASE, 'src', 'lapack', 'drivers')

# Parse missing_stubs.c to extract function definitions
def parse_stubs_file(filename):
    path = os.path.join(DRIVERS_DIR, filename)
    if not os.path.exists(path):
        return {}
    content = open(path, encoding='utf-8', errors='replace').read()
    
    # Find all FBR_EXPORT function blocks
    # Pattern: FBR_EXPORT void/int/float/double name_(...) { body }
    funcs = {}
    i = 0
    lines = content.split('\n')
    while i < len(lines):
        line = lines[i]
        m = re.match(r'^FBR_EXPORT\s+(void|int|float|double)\s+(\w+)\s*\(', line)
        if m:
            ret_type = m.group(1)
            fname = m.group(2)
            # Collect lines until closing brace
            func_lines = [line]
            depth = line.count('{') - line.count('}')
            j = i + 1
            while j < len(lines) and depth > 0:
                func_lines.append(lines[j])
                depth += lines[j].count('{') - lines[j].count('}')
                j += 1
            funcs[fname] = '\n'.join(func_lines)
            i = j
        else:
            i += 1
    return funcs

stubs = {}
stubs.update(parse_stubs_file('missing_stubs.c'))
stubs.update(parse_stubs_file('extra_precise_stubs.c'))
print(f"Loaded {len(stubs)} stubs: {list(stubs.keys())[:10]}...")

# For each cleared stub .c in drivers, restore what we can
fixed = 0
for fname in os.listdir(DRIVERS_DIR):
    if not fname.endswith('.c'):
        continue
    stem = fname[:-2]  # remove .c
    # The Fortran name is stem + _
    fortran_name = stem + '_'
    
    if fortran_name not in stubs:
        continue
    
    fpath = os.path.join(DRIVERS_DIR, fname)
    content = open(fpath, encoding='utf-8', errors='replace').read()
    
    # Check if it's a cleared stub (no function body)
    if re.search(r'^(FBR_EXPORT\s+)?(void|int|float|double)', content, re.MULTILINE):
        # Has a function already
        print(f"  SKIP {fname}: already has function")
        continue
    
    # It's a cleared stub - restore the function from missing_stubs
    func_body = stubs[fortran_name]
    
    # Ensure it has the right includes
    if 'fbr_export.h' not in content and 'blas_reference.h' not in content and 'blas_attributes.h' not in content:
        new_content = '#include <fbr_export.h>\n' + content + '\n' + func_body + '\n'
    else:
        new_content = content + '\n' + func_body + '\n'
    
    with open(fpath, 'w', encoding='utf-8') as f:
        f.write(new_content)
    
    print(f"  Restored: {fname}")
    fixed += 1

print(f"\nRestored {fixed} stub files")
