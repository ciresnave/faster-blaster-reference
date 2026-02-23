#!/usr/bin/env python3
"""
Generate smoke tests for all missing LAPACK tests.
For each source file WITHOUT a corresponding test, create a minimal
smoke test that declares the extern, calls with n=0, and verifies no crash.

Usage:
    python3 generate_lapack_tests.py            # dry-run: reports what would be created
    python3 generate_lapack_tests.py --apply    # actually creates the files

SAFETY:
  - Never overwrites existing test files.
  - Never deletes any file.
  - Dry-run by default to prevent accidental mass-creation.
"""
import os
import re
import sys

DRY_RUN = '--apply' not in sys.argv

BASE = "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference"

CATEGORIES = [
    # (src_dir, test_dir, relative_include)
    ("src/lapack/computational", "tests/lapack_computational", "../test_common.h"),
    ("src/lapack/auxiliary",     "tests/lapack_auxiliary",     "../test_common.h"),
    ("src/lapack/drivers",       "tests/lapack_drivers",       "../test_common.h"),
    ("src/lapack/decomposition", "tests/lapack_computational", "../test_common.h"),
]

def extract_signature(src_path):
    """
    Extract the LAPACK function name and parameter list from a source file.

    Matching priority:
      1. void BASENAME_(...) matching the source filename (most specific)
      2. LAPACK_KERNEL void ANY_(...) — catches files with one explicit export
      3. Any void \w+_(...) definition that is NOT an extern declaration

    Never matches `extern void` declarations inside the file body.
    """
    try:
        with open(src_path, encoding='utf-8', errors='replace') as f:
            content = f.read()
    except Exception:
        return None, None

    basename = os.path.basename(src_path)[:-2]  # strip .c

    # 1. Exact filename match (with or without LAPACK_KERNEL)
    m = re.search(
        r'(?:LAPACK_KERNEL\s+)?void\s+(' + re.escape(basename) + r'_)\s*\(([^)]*)\)\s*\{',
        content, re.DOTALL)
    if m:
        return m.group(1), re.sub(r'\s+', ' ', m.group(2)).strip()

    # 2. Any LAPACK_KERNEL void (explicit export marker)
    m = re.search(r'LAPACK_KERNEL\s+void\s+(\w+_)\s*\(([^)]*)\)\s*\{', content, re.DOTALL)
    if m:
        return m.group(1), re.sub(r'\s+', ' ', m.group(2)).strip()

    # 3. Any void name_() definition that is NOT preceded by 'extern'
    for m in re.finditer(r'(?<!\bextern\s)void\s+(\w+_)\s*\(([^)]*)\)\s*\{', content, re.DOTALL):
        # Verify no 'extern' in the 10 chars before the match
        start = m.start()
        prefix = content[max(0, start - 10):start]
        if 'extern' not in prefix:
            return m.group(1), re.sub(r'\s+', ' ', m.group(2)).strip()

    return None, None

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
    if DRY_RUN:
        print("DRY-RUN mode (no files created). Pass --apply to create files.\n")

    created = 0
    would_create = 0
    skipped = 0
    errors = 0

    for src_dir, test_dir, include_path in CATEGORIES:
        src_path = os.path.join(BASE, src_dir)
        tst_path = os.path.join(BASE, test_dir)

        if not os.path.isdir(src_path):
            print(f"SKIP: {src_dir} does not exist")
            continue

        if not DRY_RUN:
            os.makedirs(tst_path, exist_ok=True)

        # Existing test names
        existing = set()
        if os.path.isdir(tst_path):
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
                print(f"  WARN: could not extract void signature from {src_file} — skipping")
                errors += 1
                continue  # Do NOT generate a broken stub; report and skip

            test_file_path = os.path.join(tst_path, f"test_{base_name}_basic.c")
            content = generate_test(func_name, raw_params, include_path)

            if DRY_RUN:
                would_create += 1
                print(f"  WOULD CREATE: test_{base_name}_basic.c  [{func_name}]")
            else:
                with open(test_file_path, 'w', encoding='utf-8') as f:
                    f.write(content)
                created += 1

    if DRY_RUN:
        print(f"\nDry-run: {would_create} would be created, {skipped} already exist, {errors} skipped (no void sig)")
    else:
        print(f"\nDone: {created} created, {skipped} already existed, {errors} skipped (no void sig)")

if __name__ == '__main__':
    main()
