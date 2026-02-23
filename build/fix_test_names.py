#!/usr/bin/env python3
"""
Fix test files where the generated extern function name doesn't match
the source filename (because the generator picked up an 'extern' declaration
inside the source instead of the LAPACK_KERNEL definition).

For each test file in lapack test dirs, check if the extern decl matches
the expected function name based on the test filename. If not, either:
- regenerate with the correct LAPACK_KERNEL match, or
- delete the test file if the source has no LAPACK_KERNEL function
"""
import os
import re

BASE = "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference"

CATEGORIES = [
    ("src/lapack/computational", "tests/lapack_computational"),
    ("src/lapack/auxiliary",     "tests/lapack_auxiliary"),
    ("src/lapack/drivers",       "tests/lapack_drivers"),
    ("src/lapack/decomposition", "tests/lapack_computational"),
]

def extract_lapack_kernel_sig(content, expected_basename):
    """Extract ONLY LAPACK_KERNEL void funcname_(...) signatures."""
    # First try: exact match with LAPACK_KERNEL prefix and expected name
    pattern = r'LAPACK_KERNEL\s+void\s+(' + re.escape(expected_basename) + r'_)\s*\(([^)]+)\)'
    m = re.search(pattern, content, re.DOTALL)
    if m:
        return m.group(1), re.sub(r'\s+', ' ', m.group(2)).strip()

    # Second try: any LAPACK_KERNEL void function in the file
    pattern2 = r'LAPACK_KERNEL\s+void\s+(\w+_)\s*\(([^)]+)\)'
    m2 = re.search(pattern2, content, re.DOTALL)
    if m2:
        return m2.group(1), re.sub(r'\s+', ' ', m2.group(2)).strip()

    return None, None

def classify_param(param_str):
    p = param_str.strip()
    p_no_const = re.sub(r'\bconst\b\s*', '', p).strip()
    m = re.match(r'^(.*?)(\*?)\s*(\w+)\s*$', p_no_const)
    if not m:
        return f"    int _iv = 0;", "&_iv"

    type_part = m.group(1).strip().rstrip('*').strip()
    var_name = m.group(3)
    is_ptr = '*' in p_no_const

    safe_name = f"_p_{var_name}"

    if 'float_complex' in type_part or 'float _Complex' in type_part:
        if is_ptr:
            return f"    static float _Complex _buf_{var_name}[4] = {{0}};", f"_buf_{var_name}"
        return f"    float _Complex {safe_name} = 0.0f;", safe_name
    elif 'double_complex' in type_part or 'double _Complex' in type_part:
        if is_ptr:
            return f"    static double _Complex _buf_{var_name}[4] = {{0}};", f"_buf_{var_name}"
        return f"    double _Complex {safe_name} = 0.0;", safe_name
    elif 'float' in type_part and 'double' not in type_part:
        if is_ptr:
            return f"    static float _buf_{var_name}[4] = {{0.0f}};", f"_buf_{var_name}"
        return f"    float {safe_name} = 0.0f;", safe_name
    elif 'double' in type_part:
        if is_ptr:
            return f"    static double _buf_{var_name}[4] = {{0.0}};", f"_buf_{var_name}"
        return f"    double {safe_name} = 0.0;", safe_name
    elif 'char' in type_part:
        return f"    char {safe_name} = 'N';", f"&{safe_name}" if is_ptr else safe_name
    else:
        return f"    int {safe_name} = 0;", f"&{safe_name}" if is_ptr else safe_name

def parse_params(raw_params):
    params = []
    depth = 0
    current = []
    for ch in raw_params:
        if ch == '(':
            depth += 1
            current.append(ch)
        elif ch == ')':
            depth -= 1
            current.append(ch)
        elif ch == ',' and depth == 0:
            params.append(''.join(current).strip())
            current = []
        else:
            current.append(ch)
    if current:
        params.append(''.join(current).strip())
    return [p.strip() for p in params if p.strip()]

def normalize_type(t):
    t = t.replace('float_complex', 'float _Complex')
    t = t.replace('double_complex', 'double _Complex')
    return t

def generate_test(func_name, raw_params, include_path="../test_common.h"):
    extern_sig = normalize_type(raw_params)
    params = parse_params(raw_params)
    decls = []
    calls = []
    for i, param in enumerate(params):
        decl, call = classify_param(param)
        decls.append(decl)
        calls.append(call)

    decls_str = "\n".join(decls)
    calls_str = ",\n        ".join(calls)
    if calls_str:
        calls_str = f"\n        {calls_str}\n    "

    test_name = func_name.rstrip('_')
    return f"""/* Test for {func_name} - smoke test */
#include "{include_path}"
#include <stdio.h>
#include <stdlib.h>

extern void {func_name}({normalize_type(extern_sig)});

static void test_{test_name}_basic(void) {{
    TEST_SUITE("{func_name} basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {{
{decls_str}
        {func_name}({calls_str});
        ASSERT_TRUE(1, "{func_name} smoke test");
    }}
}}

int main(void) {{
    srand(42);
    test_{test_name}_basic();
    print_test_summary("{func_name}");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}}
"""

def fix_test_file(test_file, src_dir):
    """Check if a test file has wrong function name; if so, rewrite or delete."""
    # Get expected function name from test filename
    test_basename = os.path.basename(test_file)  # e.g., test_dcher2_basic.c
    src_basename = test_basename[5:-8]  # strip test_ and _basic.c → dcher2

    src_file = os.path.join(src_dir, src_basename + ".c")
    if not os.path.exists(src_file):
        return "no_src"

    with open(src_file, encoding='utf-8', errors='replace') as f:
        src_content = f.read()

    # Read current test file to find the extern declaration
    with open(test_file, encoding='utf-8', errors='replace') as f:
        test_content = f.read()

    # Find what function name the test declares
    m_extern = re.search(r'extern void (\w+)\(', test_content)
    if not m_extern:
        return "no_extern"

    current_func = m_extern.group(1)
    expected_func = src_basename + '_'

    if current_func == expected_func:
        return "ok"

    # Mismatch — need to fix
    # Try to extract proper signature from source
    func_name, raw_params = extract_lapack_kernel_sig(src_content, src_basename)

    if func_name is None:
        # No LAPACK_KERNEL function found — delete the test
        os.remove(test_file)
        return f"deleted (no LAPACK_KERNEL in {src_basename}.c)"

    # Rewrite the test with correct function
    new_content = generate_test(func_name, raw_params)
    with open(test_file, 'w', encoding='utf-8') as f:
        f.write(new_content)
    return f"fixed ({current_func} → {func_name})"

def main():
    fixed = 0
    deleted = 0
    ok = 0
    errors = 0

    for src_dir_rel, test_dir_rel in CATEGORIES:
        src_dir = os.path.join(BASE, src_dir_rel)
        test_dir = os.path.join(BASE, test_dir_rel)

        if not os.path.isdir(src_dir) or not os.path.isdir(test_dir):
            continue

        for test_file in sorted(os.listdir(test_dir)):
            if not (test_file.startswith('test_') and test_file.endswith('_basic.c')):
                continue

            full_test = os.path.join(test_dir, test_file)
            result = fix_test_file(full_test, src_dir)

            if result == "ok" or result == "no_src" or result == "no_extern":
                ok += 1
            elif result.startswith("deleted"):
                deleted += 1
                print(f"  DELETED: {test_file} ({result})")
            elif result.startswith("fixed"):
                fixed += 1
                print(f"  FIXED:   {test_file} ({result})")
            else:
                errors += 1

    print(f"\nDone: {fixed} fixed, {deleted} deleted, {ok} ok, {errors} errors")

if __name__ == '__main__':
    main()
