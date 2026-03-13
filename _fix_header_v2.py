"""
Fix ALL remaining broken forward declarations in lapack_forward_decls.h.
This version fixes all occurrences, not just the first.
"""
import os
import re

HEADER_PATH = 'include/lapack_forward_decls.h'
COMP_DIR = 'src/lapack/computational'

with open(HEADER_PATH, 'r', encoding='utf-8', errors='ignore') as f:
    header = f.read()

# Find all remaining broken declarations - patterns:
# void fname(int *info);
# void fname();
broken_patterns = re.findall(r'void\s+(\w+)\s*\(\s*(?:int\s*\*\s*info\s*)?\)\s*;', header)

# Unique broken function names
broken_names = sorted(set(n for n in broken_patterns if not n.endswith('_')))

print(f"Found {len(broken_names)} broken declarations")

fixes_applied = 0
not_found = []

for name in broken_names:
    # Try to find correct signature from .c file alias definition
    c_file = os.path.join(COMP_DIR, f'{name}.c')
    correct_params = None
    
    # First try: look for alias definition in .c file
    if os.path.exists(c_file):
        with open(c_file, 'r', encoding='utf-8', errors='ignore') as f:
            c_content = f.read()
        
        # Look for: FBR_EXPORT void name(params) {
        alias_match = re.search(
            r'FBR_EXPORT\s+void\s+' + re.escape(name) + r'\s*\(([^)]+)\)\s*\{',
            c_content
        )
        if alias_match:
            correct_params = alias_match.group(1).strip()
    
    # Second try: look for underscore version in same .c file
    if not correct_params and os.path.exists(c_file):
        with open(c_file, 'r', encoding='utf-8', errors='ignore') as f:
            c_content = f.read()
        
        underscore_match = re.search(
            r'(?:LAPACK_KERNEL\s+)?(?:FBR_EXPORT\s+)?void\s+' + re.escape(name) + r'_\s*\(([^)]+)\)\s*\{',
            c_content
        )
        if underscore_match:
            correct_params = underscore_match.group(1).strip()
    
    # Third try: look for underscore declaration in header itself
    if not correct_params:
        underscore_decl = re.search(
            r'void\s+' + re.escape(name) + r'_\s*\(([^;]+)\)\s*;',
            header
        )
        if underscore_decl:
            correct_params = underscore_decl.group(1).strip()
    
    if not correct_params:
        not_found.append(name)
        continue
    
    # Replace ALL occurrences of broken declaration
    broken_re = r'void\s+' + re.escape(name) + r'\s*\(\s*(?:int\s*\*\s*info\s*)?\)\s*;'
    replacement = f'void {name}({correct_params});'
    new_header, count = re.subn(broken_re, replacement, header)
    if count > 0:
        header = new_header
        fixes_applied += count
    else:
        not_found.append(f"{name} (pattern not found)")

# Also fix void name() with no args (void params style)
void_pattern_names = re.findall(r'void\s+(\w+)\s*\(\s*void\s*\)\s*;', header)
for name in void_pattern_names:
    if name.endswith('_'):
        continue
    c_file = os.path.join(COMP_DIR, f'{name}.c')
    if os.path.exists(c_file):
        with open(c_file, 'r', encoding='utf-8', errors='ignore') as f:
            c_content = f.read()
        alias_match = re.search(
            r'FBR_EXPORT\s+void\s+' + re.escape(name) + r'\s*\(([^)]+)\)\s*\{',
            c_content
        )
        if alias_match:
            correct_params = alias_match.group(1).strip()
            broken_re = r'void\s+' + re.escape(name) + r'\s*\(\s*void\s*\)\s*;'
            replacement = f'void {name}({correct_params});'
            new_header, count = re.subn(broken_re, replacement, header)
            if count > 0:
                header = new_header
                fixes_applied += count

with open(HEADER_PATH, 'w', encoding='utf-8') as f:
    f.write(header)

print(f"Applied {fixes_applied} declaration fixes")
print(f"Could not fix {len(not_found)}: {not_found[:20]}")
