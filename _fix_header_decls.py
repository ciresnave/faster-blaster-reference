"""
Fix broken forward declarations in lapack_forward_decls.h.
For each stub declaration `void fname(int *info)`, find the correct underscore
declaration `void fname_(...)` and replace with correct non-underscore version.
"""
import os
import re

HEADER_PATH = 'include/lapack_forward_decls.h'
COMP_DIR = 'src/lapack/computational'

with open(HEADER_PATH, 'r', encoding='utf-8', errors='ignore') as f:
    header = f.read()

# Find all broken "void fname(int *info);" or "void fname();" declarations
# These are the stubs from the auto-generated section
broken = re.findall(r'void\s+(\w+)\s*\(\s*(?:int\s*\*info\s*)?\)\s*;', header)

# For each broken declaration, try to find the correct signature from:
# 1. The _ version in header itself
# 2. The .c file implementation

fixes = 0
skipped = []

for name in broken:
    if name.endswith('_'):
        continue  # skip underscore versions
    
    # Look for the underscore version in the header
    # Pattern: void name_(param1, param2, ...);
    underscore_name = name + '_'
    underscore_pattern = r'void\s+' + re.escape(underscore_name) + r'\s*\(([^;]+)\)\s*;'
    underscore_match = re.search(underscore_pattern, header)
    
    if not underscore_match:
        # Try to get it from the .c file
        c_file = os.path.join(COMP_DIR, f'{name}.c')
        if os.path.exists(c_file):
            with open(c_file, 'r', encoding='utf-8', errors='ignore') as f:
                c_content = f.read()
            # Look for the alias function (non-underscore) definition 
            alias_match = re.search(
                r'FBR_EXPORT\s+void\s+' + re.escape(name) + r'\s*\(([^)]+)\)\s*\{',
                c_content
            )
            if alias_match:
                correct_params = alias_match.group(1).strip()
            else:
                skipped.append(f"No underscore or alias found: {name}")
                continue
        else:
            skipped.append(f"No underscore found: {name}")
            continue
    else:
        correct_params = underscore_match.group(1).strip()
    
    # Now replace broken declaration with correct one
    # The broken pattern can be: void name(int *info); or void name();
    broken_pattern = r'void\s+' + re.escape(name) + r'\s*\(\s*(?:int\s*\*\s*info\s*)?\)\s*;'
    broken_match = re.search(broken_pattern, header)
    if broken_match:
        old_decl = broken_match.group(0)
        new_decl = f'void {name}({correct_params});'
        # Only replace if different
        if old_decl.strip().rstrip(';') != new_decl.strip().rstrip(';'):
            header = header.replace(old_decl, new_decl, 1)
            fixes += 1
    else:
        skipped.append(f"Could not find broken pattern for {name}")

with open(HEADER_PATH, 'w', encoding='utf-8') as f:
    f.write(header)

print(f"Fixed {fixes} declarations")
if skipped:
    print(f"Skipped {len(skipped)}:")
    for s in skipped[:20]:
        print(f"  {s}")
