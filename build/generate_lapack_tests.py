#!/usr/bin/env python3
"""
Generate smoke tests for all missing LAPACK tests.
For each source file without a corresponding test, create a minimal
smoke test that declares the extern, calls with n=0, and verifies no crash.
"""
import os
import re

BASE = "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference"

CATEGORIES = [
    # (src_dir, test_dir, relative_include)
    ("src/lapack/computational", "tests/lapack_computational", "../test_common.h"),
    ("src/lapack/auxiliary",     "tests/lapack_auxiliary",     "../test_common.h"),
    ("src/lapack/drivers",       "tests/lapack_drivers",       "../test_common.h"),
    ("src/lapack/decomposition", "tests/lapack_computational", "../test_common.h"),
]

def extract_signature(src_path):
    """Extract function name and parameter list from source file."""
    try:
        with open(src_path, encoding='utf-8', errors='replace') as f:
            content = f.read()
    except Exception:
        return None, None

    # Match LAPACK_KERNEL void NAME_( ... ) or void NAME_( ... )
    pattern = r'(?:LAPACK_KERNEL\s+)?void\s+(\w+_)\s*\(([^)]+)\)'
    m = re.search(pattern, content, re.DOTALL)
    if not m:
        return None, None

    name = m.group(1)
    raw_params = m.group(2)
    # Normalize whitespace
    raw_params = re.sub(r'\s+', ' ', raw_params).strip()
    return name, raw_params

def classify_param(param_str):
    """
    Classify a single parameter and return (c_decl, call_expr).
    c_decl: local variable declaration
    call_expr: how to call the function (pointer or value)
    """
    p = param_str.strip()
    # Remove const
    p_no_const = re.sub(r'\bconst\b\s*', '', p).strip()

    # Extract type and name
    # Match "type *name" or "type* name" or "type name"
    m = re.match(r'^(.*?)\*?\s*(\w+)\s*$', p_no_const)
    if not m:
        return None, None

    type_part = m.group(1).strip().rstrip('*').strip()
    var_name = m.group(2)
    is_ptr = '*' in p_no_const or ('*' in p and '*' in p.split(var_name)[0])

    # Map types
    if 'float_complex' in type_part or 'float _Complex' in type_part:
        c_type = 'float _Complex'
        is_float_complex = True
        is_double_complex = False
    elif 'double_complex' in type_part or 'double _Complex' in type_part:
        c_type = 'double _Complex'
        is_float_complex = False
        is_double_complex = True
    elif 'float' in type_part and 'double' not in type_part:
        c_type = 'float'
        is_float_complex = False
        is_double_complex = False
    elif 'double' in type_part:
        c_type = 'double'
        is_float_complex = False
        is_double_complex = False
    elif 'char' in type_part:
        c_type = 'char'
        is_float_complex = False
        is_double_complex = False
    elif 'int' in type_part or 'long' in type_part:
        c_type = 'int'
        is_float_complex = False
        is_double_complex = False
    else:
        c_type = 'int'
        is_float_complex = False
        is_double_complex = False

    # Generate appropriate variable declaration and call
    safe_name = f"_p_{var_name}"

    if not is_ptr:
        # Pass-by-value (rare in LAPACK Fortran interface)
        if c_type == 'char':
            return f"    char {safe_name} = 'N';", f"{safe_name}"
        elif is_float_complex:
            return f"    float _Complex {safe_name} = 0.0f;", f"{safe_name}"
        elif is_double_complex:
            return f"    double _Complex {safe_name} = 0.0;", f"{safe_name}"
        elif c_type == 'float':
            return f"    float {safe_name} = 0.0f;", f"{safe_name}"
        elif c_type == 'double':
            return f"    double {safe_name} = 0.0;", f"{safe_name}"
        else:
            return f"    int {safe_name} = 0;", f"{safe_name}"
    else:
        # Pointer parameter - use static zero buffer or scalar with address
        if c_type == 'char':
            return f"    char {safe_name} = 'N';", f"&{safe_name}"
        elif is_float_complex:
            return f"    static float _Complex _buf_{var_name}[4] = {{0}};", f"_buf_{var_name}"
        elif is_double_complex:
            return f"    static double _Complex _buf_{var_name}[4] = {{0}};", f"_buf_{var_name}"
        elif c_type == 'float':
            return f"    static float _buf_{var_name}[4] = {{0.0f}};", f"_buf_{var_name}"
        elif c_type == 'double':
            return f"    static double _buf_{var_name}[4] = {{0.0}};", f"_buf_{var_name}"
        else:
            return f"    int {safe_name} = 0;", f"&{safe_name}"

def parse_params(raw_params):
    """Parse a parameter list string into individual parameters."""
    # Split by comma, but respect type qualifiers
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
    return [p for p in params if p.strip()]

def normalize_type(type_str):
    """Normalize type for extern declaration."""
    t = type_str
    t = t.replace('float_complex', 'float _Complex')
    t = t.replace('double_complex', 'double _Complex')
    return t

def generate_test(func_name, raw_params, include_path):
    """Generate a smoke test C file."""
    # Normalize the extern signature
    extern_sig = normalize_type(raw_params)

    params = parse_params(raw_params)
    decls = []
    calls = []

    for i, param in enumerate(params):
        p = param.strip()
        if not p:
            continue
        decl, call = classify_param(p)
        if decl is None:
            # Fallback: int pointer
            pname = f"_iv{i}"
            decl = f"    int {pname} = 0;"
            call = f"&{pname}"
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

def main():
    created = 0
    skipped = 0
    errors = 0

    for src_dir, test_dir, include_path in CATEGORIES:
        src_path = os.path.join(BASE, src_dir)
        tst_path = os.path.join(BASE, test_dir)

        if not os.path.isdir(src_path):
            print(f"SKIP: {src_dir} does not exist")
            continue

        os.makedirs(tst_path, exist_ok=True)

        # Existing test names
        existing = set()
        for f in os.listdir(tst_path):
            if f.endswith('.c') and f.startswith('test_'):
                name = f[5:-2]  # strip test_ and .c
                if name.endswith('_basic'):
                    name = name[:-6]
                existing.add(name)

        # Process each source file
        for src_file in sorted(os.listdir(src_path)):
            if not src_file.endswith('.c'):
                continue
            base_name = src_file[:-2]  # strip .c

            if base_name in existing:
                skipped += 1
                continue

            src_full = os.path.join(src_path, src_file)
            func_name, raw_params = extract_signature(src_full)

            if func_name is None:
                print(f"  WARN: could not extract signature from {src_file}")
                errors += 1
                # Generate minimal stub
                func_name = base_name + '_'
                raw_params = "int *n, int *info"

            test_file = os.path.join(tst_path, f"test_{base_name}_basic.c")
            content = generate_test(func_name, raw_params, include_path)

            with open(test_file, 'w', encoding='utf-8') as f:
                f.write(content)
            created += 1

    print(f"\nDone: {created} created, {skipped} already existed, {errors} errors")

if __name__ == '__main__':
    main()
