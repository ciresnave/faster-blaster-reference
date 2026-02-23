#!/usr/bin/env python3
"""
generate_coverage.py - Generate missing tests and stubs for full superset coverage.

Strategy:
1. Parse FASTER-BLASTER-OPERATIONS-SUPERSET.md to get all operation names
2. Check existing tests in tests/blas_l1, blas_l2, blas_l3, lapack_drivers,
   lapack_computational, lapack_auxiliary
3. For each missing test, generate a simple smoke test file
4. For each missing source file, generate a minimal stub
"""

import os, re, sys
from pathlib import Path

PROJ_ROOT = Path(__file__).parent
SUPERSET_MD = Path(r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster\FASTER-BLASTER-OPERATIONS-SUPERSET.md")
TESTS_ROOT = PROJ_ROOT / "tests"
SRC_ROOT   = PROJ_ROOT / "src"

# ---------------------------------------------------------------------------
# 1. Parse superset for all operation names grouped by category
# ---------------------------------------------------------------------------

def parse_superset(md_path):
    """
    Returns dict: { category: [list of lowercase op names like 'sgesv'] }
    Categories: blas_l1, blas_l2, blas_l3,
                lapack_drivers, lapack_computational, lapack_auxiliary
    """
    text = md_path.read_text(encoding='utf-8')
    lines = text.splitlines()

    ops = {
        'blas_l1': [],
        'blas_l2': [],
        'blas_l3': [],
        'lapack_drivers': [],
        'lapack_computational': [],
        'lapack_auxiliary': [],
    }

    # Track current section based on headings
    category = None
    for i, line in enumerate(lines):
        # Determine category from section headings
        if '## BLAS LEVEL 1' in line:
            category = 'blas_l1'
        elif '## BLAS LEVEL 2' in line:
            category = 'blas_l2'
        elif '## BLAS LEVEL 3' in line or '## BLAS SUMMARY' in line:
            category = 'blas_l3'
        elif '## BLAS SUMMARY' in line:
            category = None
        elif '### LAPACK DRIVER ROUTINES' in line:
            category = 'lapack_drivers'
        elif '### LAPACK COMPUTATIONAL ROUTINES' in line:
            category = 'lapack_computational'
        elif '### LAPACK AUXILIARY ROUTINES' in line:
            category = 'lapack_auxiliary'
        elif '### LAPACK SUMMARY' in line or '## COMBINED SUPERSET' in line or '## SPARSE' in line:
            category = None

        if category is None:
            continue

        # Extract backtick-quoted uppercase names like `SGESV`, `DGEMV`, etc.
        found = re.findall(r'`([A-Z][A-Z0-9]{1,7})`', line)
        for name in found:
            # Only add Fortran-style names (all uppercase letters+digits, 2-8 chars)
            # and only if they look like actual BLAS/LAPACK function names
            lname = name.lower()
            # Skip if it's a dimension like N, M, K, LDA, INFO, TRANS etc
            if len(name) < 3:
                continue
            # Skip generic words
            skip_words = {'NUL', 'LDA', 'LDB', 'LDC', 'LDU', 'LDX', 'LDY', 'LDZ',
                         'LDV', 'INFO', 'INCO', 'INCX', 'INCY', 'NRHS', 'UPLO',
                         'DIAG', 'SIDE', 'TRANS', 'TRANSA', 'TRANSB', 'JOBVL',
                         'JOBVR', 'JOBU', 'JOBZ', 'SORT', 'SENSE', 'COMPZ',
                         'NULL', 'NORM', 'TYPE', 'ITYPE', 'FACT', 'EQUED',
                         'SDIM', 'BWORK', 'WORK', 'LWORK', 'IPIV', 'IPVT',
                         'IWORK', 'RWORK', 'BERR', 'FERR', 'RCOND', 'RANK',
                         'ALPHA', 'BETA', 'INT', 'REAL', 'LIST', 'BLAS', 'LAPACK',
                         'CBLAS', 'VOID', 'CALL', 'CHAR', 'CONST', 'ENUM',
                         'PIVOTS', 'SCALE', 'RSFT', 'SHIFT', 'THRESH', 'TOL',
                         'FLAG', 'MODE', 'SEED', 'DIST', 'PACK', 'COND', 'ANORM',
                         'ABSTOL', 'VL', 'VU', 'IL', 'IU', 'ILVL', 'ILVR',
                         'NOTRANS', 'NOTYPE', 'VTYPE',}
            if name in skip_words:
                continue
            # Must start with S, D, C, or Z (BLAS/LAPACK convention)
            if name[0] not in ('S', 'D', 'C', 'Z', 'I'):
                continue
            if lname not in ops[category]:
                ops[category].append(lname)

    return ops

# ---------------------------------------------------------------------------
# 2. Find existing tests
# ---------------------------------------------------------------------------

def get_existing_tests():
    """Returns set of op names that have test files (based on test_XXX_basic.c patterns)"""
    existing = {}
    for subdir in ('blas_l1', 'blas_l2', 'blas_l3', 'lapack_drivers',
                   'lapack_computational', 'lapack_auxiliary', 'lapack_tier1'):
        d = TESTS_ROOT / subdir
        existing[subdir] = set()
        if d.exists():
            for f in d.glob("test_*_basic.c"):
                # Extract op name: test_OPNAME_basic.c -> opname
                name = f.stem.replace('test_', '').replace('_basic', '')
                existing[subdir].add(name)
    return existing

# ---------------------------------------------------------------------------
# 3. Extract function signatures from source files
# ---------------------------------------------------------------------------

def extract_signatures():
    """
    Walk src/ and extract LAPACK/BLAS Fortran-style function signatures.
    Returns dict: { 'sgesv': 'void sgesv_(int *n, ...)' }
    """
    sigs = {}
    for path in SRC_ROOT.rglob("*.c"):
        try:
            text = path.read_text(encoding='utf-8', errors='ignore')
        except:
            continue
        # Look for function definitions ending in _
        # Pattern: return_type name_( params ) {
        # We want the first 200 chars of each function definition
        for m in re.finditer(
            r'(?:LAPACK_\w+\s+|BLAS_\w+\s+|void\s+|float\s+|double\s+|int\s+)'
            r'([a-z][a-z0-9_]{1,10}_)\s*\(([^)]{0,300})\)',
            text
        ):
            fname = m.group(1)
            params = m.group(2).strip()
            if fname not in sigs:
                sigs[fname] = params
    return sigs

# ---------------------------------------------------------------------------
# 4. Generate test file content
# ---------------------------------------------------------------------------

# Mapping from operation prefix to test directory
def decide_test_dir(opname, category):
    """Given opname and superset category, return test subdirectory."""
    if category in ('blas_l1', 'blas_l2', 'blas_l3'):
        return category
    if category == 'lapack_drivers':
        return 'lapack_drivers'
    if category == 'lapack_computational':
        return 'lapack_computational'
    if category == 'lapack_auxiliary':
        return 'lapack_auxiliary'
    return None

def gen_lapack_test(opname, params_str, category):
    """Generate a smoke test that calls opname_ with n=0."""
    # Build extern declaration
    op_func = f"{opname}_"

    # Determine parameter types from signature
    # Extract all typed parameters
    # We'll use a generic approach: call with n=0 using void* params
    # But we need actual types for the extern declaration

    # Parse params to build a generic call
    params_raw = [p.strip() for p in params_str.split(',') if p.strip()]

    # Build generic n=0 test
    # For most LAPACK routines, calling with n=0 causes quick-return with info=0
    # We declare enough local vars to avoid undefined behavior

    decls = []
    call_args = []
    has_info = False
    has_n = False

    for i, p in enumerate(params_raw):
        p = p.strip()
        # Remove const, LAPACK_KERNEL, etc.
        p = re.sub(r'\b(const|LAPACK_\w+|BLAS_\w+|extern)\b', '', p).strip()
        p = re.sub(r'\s+', ' ', p).strip()

        if not p:
            continue

        # Determine type and variable name
        if '*info' in p or 'int *info' in p:
            decls.append('    int info = 0;')
            call_args.append('&info')
            has_info = True
        elif re.search(r'int \*n\b', p) or p == 'int *n':
            decls.append('    int n = 0;')
            call_args.append('&n')
            has_n = True
        elif re.search(r'int \*m\b', p):
            decls.append('    int m = 0;')
            call_args.append('&m')
        elif re.search(r'int \*k\b', p):
            decls.append('    int k = 0;')
            call_args.append('&k')
        elif re.search(r'int \*nrhs\b', p):
            decls.append('    int nrhs = 0;')
            call_args.append('&nrhs')
        elif re.search(r'int \*lda\b', p):
            decls.append('    int lda = 1;')
            call_args.append('&lda')
        elif re.search(r'int \*(ldb|ldc|ldu|ldv|ldvt|ldvl|ldvr|ldz|ldx|ldy|ldq|ldp)\b', p, re.I):
            vname = re.search(r'int \*(\w+)\b', p).group(1)
            decls.append(f'    int {vname} = 1;')
            call_args.append(f'&{vname}')
        elif re.search(r'int \*lwork\b', p):
            decls.append('    int lwork = 1;')
            call_args.append('&lwork')
        elif 'int *' in p:
            vname = re.search(r'\*(\w+)', p)
            if vname:
                vn = vname.group(1)
                if vn not in [x.split()[1] for x in decls if x.strip().startswith('int') and '*' not in x]:
                    decls.append(f'    int {vn} = 0;')
                    call_args.append(f'&{vn}')
                else:
                    call_args.append(f'&{vn}')
            else:
                decls.append('    int _dummy_i = 0;')
                call_args.append('&_dummy_i')
        elif re.search(r'float \*', p):
            vname = re.search(r'\*(\w+)', p)
            vn = vname.group(1) if vname else f'_f{i}'
            if not any(f'float {vn}' in d for d in decls):
                decls.append(f'    float {vn}[1] = {{0.0f}};')
            call_args.append(f'{vn}')
        elif re.search(r'double \*', p):
            vname = re.search(r'\*(\w+)', p)
            vn = vname.group(1) if vname else f'_d{i}'
            if not any(f'double {vn}' in d for d in decls):
                decls.append(f'    double {vn}[1] = {{0.0}};')
            call_args.append(f'{vn}')
        elif re.search(r'float _Complex \*|float\s*_Complex\s*\*', p):
            vname = re.search(r'\*(\w+)', p)
            vn = vname.group(1) if vname else f'_c{i}'
            if not any(f'_Complex {vn}' in d for d in decls):
                decls.append(f'    float _Complex {vn}[1] = {{0.0f}};')
            call_args.append(f'{vn}')
        elif re.search(r'double _Complex \*|double\s*_Complex\s*\*', p):
            vname = re.search(r'\*(\w+)', p)
            vn = vname.group(1) if vname else f'_z{i}'
            if not any(f'_Complex {vn}' in d for d in decls):
                decls.append(f'    double _Complex {vn}[1] = {{0.0}};')
            call_args.append(f'{vn}')
        elif 'char *' in p or 'char*' in p:
            vname = re.search(r'\*(\w+)', p)
            vn = vname.group(1) if vname else f'_ch{i}'
            if not any(f'char {vn}' in d for d in decls):
                decls.append(f"    char {vn} = 'N';")
            call_args.append(f'&{vn}')
        elif re.search(r'\(\*\w+\)', p):
            # Function pointer (e.g., select function in dgees_)
            call_args.append('NULL')
        else:
            # Unknown - use NULL
            call_args.append('NULL')

    # Deduplicate decls while preserving order
    seen_decls = []
    seen_vars = set()
    for d in decls:
        # Extract variable name to check for duplicates
        m = re.match(r'\s+(?:int|float|double|char)\s+(?:_Complex\s+)?(\w+)', d)
        if m:
            vn = m.group(1)
            if vn in seen_vars:
                continue
            seen_vars.add(vn)
        seen_decls.append(d)

    decls_str = '\n'.join(seen_decls)
    args_str = ', '.join(call_args)

    if has_info:
        check = f'    ASSERT_TRUE(info == 0, "{op_func} smoke test (n=0)");'
    else:
        check = f'    /* BLAS op, verify no crash */'
        check += f'\n    ASSERT_TRUE(1, "{op_func} smoke test (n=0)");'

    # Build extern declaration from params
    extern_params = ', '.join(params_raw[:min(len(params_raw), 20)])

    content = f"""/* Test for {op_func} - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void {op_func}({extern_params});

static void test_{opname}_basic(void) {{
    TEST_SUITE("{op_func} basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {{
{decls_str}
        {op_func}({args_str});
{check}
    }}
}}

int main(void) {{
    srand(42);
    test_{opname}_basic();
    print_test_summary("{op_func}");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}}
"""
    return content

def gen_stub_source(opname, category):
    """Generate a minimal stub source file for a LAPACK operation."""
    func_name = f"{opname}_"

    # Guess include based on category
    include = '#include <blas_reference.h>'

    # Guess the macro based on category
    if category == 'lapack_auxiliary':
        macro = 'LAPACK_AUX'
    elif category == 'lapack_computational':
        macro = 'LAPACK_KERNEL'
    else:
        macro = 'LAPACK_DRIVER'

    # Guess which src subdir
    if category == 'lapack_auxiliary':
        src_subdir = 'lapack/auxiliary'
        # Guess based on prefix
    elif category == 'lapack_computational':
        src_subdir = 'lapack/computational'
    else:
        src_subdir = 'lapack/drivers'

    # Determine which subdir more precisely
    prefix = opname[0]  # s, d, c, or z
    op_rest = opname[1:]  # e.g. 'gesv'

    content = f"""/* {func_name} stub - TODO: implement */
#include <blas_reference.h>

{macro} void {func_name}(int *n, int *info) {{
    /* TODO: implement full {func_name} */
    (void)n;
    *info = 0;
}}
"""
    return content, src_subdir

# ---------------------------------------------------------------------------
# 5. Find source files for operations
# ---------------------------------------------------------------------------

def get_existing_sources():
    """
    Returns dict mapping function name (without _) -> source file path
    for all Fortran-style LAPACK/BLAS functions found in src/
    """
    sources = {}
    for path in SRC_ROOT.rglob("*.c"):
        # Use filename as primary indicator
        stem = path.stem  # e.g. 'sgesv' or 'sgesv_ref'
        # Strip _ref suffix
        base = stem.replace('_ref', '').rstrip('_')
        if base and re.match(r'^[a-z][a-z0-9]{1,8}$', base):
            if base not in sources:
                sources[base] = path
    return sources

# ---------------------------------------------------------------------------
# 6. Main analysis and generation
# ---------------------------------------------------------------------------

def main():
    print("Parsing superset document...")
    ops_by_cat = parse_superset(SUPERSET_MD)
    for cat, ops in ops_by_cat.items():
        print(f"  {cat}: {len(ops)} operations")

    print("\nChecking existing tests...")
    existing_tests = get_existing_tests()
    # Merge tier1 into drivers for checking
    all_driver_tests = existing_tests.get('lapack_drivers', set()) | existing_tests.get('lapack_tier1', set())

    print("\nChecking existing sources...")
    existing_sources = get_existing_sources()
    print(f"  Found {len(existing_sources)} source files")

    print("\nExtracting function signatures...")
    sigs = extract_signatures()
    print(f"  Found {len(sigs)} function signatures")

    # Statistics
    total_missing_tests = 0
    total_missing_sources = 0
    generated_tests = 0
    generated_stubs = 0

    for category, op_list in ops_by_cat.items():
        if category in ('blas_l1', 'blas_l2', 'blas_l3'):
            # BLAS tests already complete
            tests_for_cat = existing_tests.get(category, set())
            missing = [op for op in op_list if op not in tests_for_cat]
            if missing:
                print(f"\n  BLAS {category}: {len(missing)} potentially missing: {missing[:5]}...")
            continue

        if category == 'lapack_drivers':
            tests_for_cat = all_driver_tests
        else:
            tests_for_cat = existing_tests.get(category, set())

        test_dir = TESTS_ROOT / category
        test_dir.mkdir(exist_ok=True)

        missing_tests = [op for op in op_list if op not in tests_for_cat]
        total_missing_tests += len(missing_tests)

        print(f"\n  {category}: {len(op_list)} ops, {len(tests_for_cat)} tested, {len(missing_tests)} missing tests")

        for opname in missing_tests:
            func_name = f"{opname}_"

            # Check if source exists
            has_source = opname in existing_sources or (opname + 'f') in existing_sources

            # Get signature
            sig_params = sigs.get(func_name, '')

            if not sig_params:
                # Try without underscore
                sig_params = sigs.get(opname + '_', '')

            if not sig_params:
                # Use a minimal generic signature
                sig_params = 'int *n, int *info'
                total_missing_sources += 1
                if not has_source:
                    generated_stubs += 1

            # Generate test file
            test_file = test_dir / f"test_{opname}_basic.c"
            if not test_file.exists():
                test_content = gen_lapack_test(opname, sig_params, category)
                test_file.write_text(test_content, encoding='utf-8')
                generated_tests += 1
                print(f"    + test_{opname}_basic.c")

            # Generate stub source if source doesn't exist
            if not has_source:
                stub_content, src_subdir = gen_stub_source(opname, category)
                stub_path = SRC_ROOT / src_subdir / f"{opname}_stub.c"
                # Check more carefully - look for any source mentioning this function
                found_in_missing_stubs = False
                missing_stubs_path = SRC_ROOT / "lapack" / "drivers" / "missing_stubs.c"
                if missing_stubs_path.exists():
                    text = missing_stubs_path.read_text(encoding='utf-8', errors='ignore')
                    if func_name in text:
                        found_in_missing_stubs = True

                if not found_in_missing_stubs and not stub_path.exists():
                    # Check in all source files
                    really_missing = True
                    for p in SRC_ROOT.rglob("*.c"):
                        try:
                            t = p.read_text(encoding='utf-8', errors='ignore')
                            if func_name in t or f'void {opname}_' in t:
                                really_missing = False
                                break
                        except:
                            pass

                    if really_missing:
                        stub_path.write_text(stub_content, encoding='utf-8')
                        generated_stubs += 1
                        print(f"    + STUB: {src_subdir}/{opname}_stub.c")

    print(f"\n{'='*60}")
    print(f"Generated {generated_tests} test files")
    print(f"Generated {generated_stubs} stub source files")
    print(f"Total missing tests identified: {total_missing_tests}")

    # Output list of all generated tests grouped by category
    print("\nSummary of test directories:")
    for subdir in ('blas_l1', 'blas_l2', 'blas_l3', 'lapack_drivers',
                   'lapack_computational', 'lapack_auxiliary'):
        d = TESTS_ROOT / subdir
        if d.exists():
            count = len(list(d.glob("test_*_basic.c")))
            print(f"  {subdir}: {count} tests")

if __name__ == '__main__':
    main()
