"""
Fix test files that have old 'extern void XXX_(int *info)' declarations.
Updates them to use the correct stub signatures with proper parameter lists.
All params pass as NULL except the last 'info' param which passes &info.
"""
import os
import re

TEST_DIR = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\lapack_computational'
COMP_DIR = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\computational'

OLD_EXTERN_PATTERN = re.compile(r'extern void (\w+)_\(int \*info\);')
FBR_SIG_PATTERN_TMPL = r'FBR_EXPORT void {fn}_\s*\(([^{{]+)\)'


def get_stub_params(func_name):
    """Extract parameter list from the stub file. Returns normalized param string or None."""
    stub_file = os.path.join(COMP_DIR, func_name + '.c')
    if not os.path.exists(stub_file):
        return None
    content = open(stub_file, encoding='utf-8', errors='ignore').read()
    pattern = FBR_SIG_PATTERN_TMPL.format(fn=re.escape(func_name))
    m = re.search(pattern, content, re.DOTALL)
    if not m:
        return None
    params_str = m.group(1)
    # Normalize whitespace
    params_str = re.sub(r'\s+', ' ', params_str).strip()
    # Remove trailing comma if any
    params_str = params_str.rstrip(',').strip()
    return params_str


def parse_params(params_str):
    """Parse 'type * name, type * name, ...' into list of (type_str, name) tuples."""
    params = []
    for p in params_str.split(','):
        p = p.strip()
        if not p:
            continue
        # The name is the last word (possibly preceded by *)
        # e.g. "int * n" -> name="n", type="int *"
        # e.g. "float _Complex * a" -> name="a", type="float _Complex *"
        # e.g. "const double _Complex * tau" -> name="tau"
        parts = p.split()
        name = parts[-1].lstrip('*').strip()
        # Reconstruct type accounting for the * that might be attached to the name
        if '*' in parts[-1]:
            # e.g. "*n" — the * is with the name
            type_str = ' '.join(parts[:-1]) + ' *'
        else:
            # * is a separate token
            type_str = ' '.join(parts[:-1])
        params.append((type_str.strip(), name.strip()))
    return params


def fix_test_file(fpath, func_name, params_str):
    """Update a test file: replace old extern and call with correct versions."""
    content = open(fpath, encoding='utf-8', errors='ignore').read()

    params = parse_params(params_str)
    if not params:
        print(f'  WARN: no params parsed for {func_name}')
        return

    # Build new extern declaration
    new_extern = f'extern void {func_name}_({params_str});'

    # Generate call args: NULL for all except last 'info' param
    has_info = params[-1][1] == 'info'
    args = []
    for i, (ptype, pname) in enumerate(params):
        if pname == 'info' and i == len(params) - 1:
            args.append('&info')
        else:
            args.append('NULL')

    call = f'{func_name}_(' + ', '.join(args) + ');'

    old_extern = f'extern void {func_name}_(int *info);'
    old_call = f'{func_name}_(&info);'

    new_content = content.replace(old_extern, new_extern)
    new_content = new_content.replace(old_call, call)

    # Handle indent: the old call might have leading spaces
    # If not replaced above, try with whitespace-flexible regex
    if old_call not in content:
        print(f'  WARN: old call not found for {func_name} (may already be updated)')

    if new_content == content:
        print(f'  SKIP (no change): {os.path.basename(fpath)}')
        return

    with open(fpath, 'w', newline='\n', encoding='utf-8') as f:
        f.write(new_content)
    print(f'  FIXED: {os.path.basename(fpath)}')


def main():
    fixed = 0
    skipped = 0
    not_found = 0

    for fname in sorted(os.listdir(TEST_DIR)):
        if not fname.endswith('.c'):
            continue
        fpath = os.path.join(TEST_DIR, fname)
        content = open(fpath, encoding='utf-8', errors='ignore').read()

        m = OLD_EXTERN_PATTERN.search(content)
        if not m:
            continue  # no old pattern

        func_name = m.group(1)
        params_str = get_stub_params(func_name)

        if params_str is None:
            print(f'  NOT FOUND stub for: {func_name} (test: {fname})')
            not_found += 1
            continue

        old_content = open(fpath, encoding='utf-8', errors='ignore').read()
        fix_test_file(fpath, func_name, params_str)
        new_content = open(fpath, encoding='utf-8', errors='ignore').read()
        if new_content != old_content:
            fixed += 1
        else:
            skipped += 1

    print(f'\nSummary: fixed={fixed}, skipped={skipped}, stub_not_found={not_found}')


if __name__ == '__main__':
    main()
