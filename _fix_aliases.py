"""Fix broken C aliases in LAPACK computational files.
Files have a real `fname_` implementation but broken `fname` alias.
Fix: replace broken alias with correct forwarding call.
"""
import os
import re

fixes_made = []
errors = []

target_names = [
    'cgbequ', 'cgebak', 'cgebal', 'cgecon', 'cgeequ', 'clabrd', 'ctbtrs', 'ctptrs', 'ctrcon',
    'dgbequ', 'dgebak', 'dgebal', 'dgecon', 'dgeequ', 'dlabrd', 'dpocon', 'dtbcon', 'dtbtrs',
    'dtpcon', 'dtptrs', 'dtrcon',
    'sgbequ', 'sgebak', 'sgebal', 'sgecon', 'sgeequ', 'sgetrf', 'slabrd', 'spocon', 'stbcon',
    'stbtrs', 'stpcon', 'stptrs', 'strcon', 'strtrs',
    'zgbequ', 'zgebak', 'zgebal', 'zgecon', 'zgeequ', 'zlabrd', 'ztbtrs', 'ztptrs', 'ztrcon',
]


def fix_alias(path, name):
    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()

    # Find the underscore function to extract its signature
    # Pattern: FBR_EXPORT? LAPACK_KERNEL? void name_(...)
    sig_pattern = r'(?:LAPACK_KERNEL\s+)?(?:FBR_EXPORT\s+)?void\s+' + re.escape(name) + r'_\s*\(([^)]*(?:\([^)]*\)[^)]*)*)\)'
    sig_match = re.search(sig_pattern, content)
    if not sig_match:
        return False, f"No underscore function found in {path}"

    params_str = sig_match.group(1).strip()

    # Extract just the parameter names from the params
    # params are like: char *job, int *n, float *a, ...
    param_names = []
    for param in params_str.split(','):
        param = param.strip()
        # Get last word as parameter name, could be *name or just name
        # Remove array brackets
        param = re.sub(r'\[.*?\]', '', param).strip()
        # Get last token
        tokens = param.split()
        if tokens:
            # Strip leading * from name
            pname = tokens[-1].lstrip('*')
            if pname:
                param_names.append(pname)

    if not param_names:
        return False, f"Could not extract param names from {path}"

    # Build the correct alias  
    call_args = ', '.join(param_names)
    new_alias = f"""/* {name}: C alias for Fortran-convention {name}_ */
FBR_EXPORT void {name}({params_str}) {{
    {name}_({call_args});
}}
"""

    # Find and replace the broken alias
    # Old pattern: FBR_EXPORT void name(...) { if (info) *info = -999; }
    # Or: FBR_EXPORT void name(int *info) { if (info) *info = -999; }
    broken_patterns = [
        # Pattern 1: broken alias with just int *info
        r'(?:/\*[^*]*\*/\s*)?FBR_EXPORT\s+void\s+' + re.escape(name) + r'\s*\(\s*int\s*\*\s*info\s*\)\s*\{\s*if\s*\(\s*info\s*\)\s*\*info\s*=\s*-999\s*;\s*\}',
        # Pattern 2: broken alias with no args
        r'(?:/\*[^*]*\*/\s*)?FBR_EXPORT\s+void\s+' + re.escape(name) + r'\s*\(\s*\)\s*\{[^}]*-999[^}]*\}',
        # Pattern 3: No-underscore C alias comment followed by broken function
        r'/\*\s*No-underscore C alias.*?\*/\s*FBR_EXPORT\s+void\s+' + re.escape(name) + r'\s*\(\s*int\s*\*\s*info\s*\)\s*\{[^}]*\}',
    ]

    new_content = content
    replaced = False
    for bp in broken_patterns:
        new_content, n = re.subn(bp, new_alias.rstrip('\n'), content, count=1, flags=re.DOTALL)
        if n > 0:
            replaced = True
            break

    if not replaced:
        return False, f"Could not find broken alias in {path}"

    with open(path, 'w', encoding='utf-8') as f:
        f.write(new_content)

    return True, None


for name in target_names:
    path = f'src/lapack/computational/{name}.c'
    if not os.path.exists(path):
        errors.append(f"File not found: {path}")
        continue

    ok, err = fix_alias(path, name)
    if ok:
        fixes_made.append(name)
    else:
        errors.append(err)

print(f"Fixed: {len(fixes_made)}")
print(f"Errors: {len(errors)}")
if errors:
    for e in errors:
        print(f"  ERROR: {e}")
if fixes_made:
    print("Fixed files:")
    for f in fixes_made:
        print(f"  {f}")
