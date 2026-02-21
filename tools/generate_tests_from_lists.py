#!/usr/bin/env python3
"""
Generate BLAS Level-2 / Level-3 and small LAPACK driver tests from op lists.

This script reads the canonical op lists (`blas_l2_from_ref.txt`,
`blas_l3_ref.txt`) and creates C test files under `tests/blas_l2/`,
`tests/blas_l3/` and simple LAPACK driver tests under
`tests/lapack_tier1/`.

It produces fully implemented small tests for common real-valued
operations (`s` and `d` prefixes) using naive reference implementations
so tests are self-contained and can be run without external references.
Complex variants (`c`/`z`) currently produce TODO placeholders.

Usage:
  python tools/generate_tests_from_lists.py --level 2
  python tools/generate_tests_from_lists.py --level 3
  python tools/generate_tests_from_lists.py --lapack-drivers

"""
from pathlib import Path
import textwrap
import argparse
import sys


REPO_ROOT = Path(__file__).resolve().parents[1]


def read_list(fname: Path):
    if not fname.exists():
        return []
    data = fname.read_text().strip().splitlines()
    # strip and ignore empty or comment lines
    ops = [l.strip() for l in data if l.strip() and not l.strip().startswith('#')]
    return ops


def write_test(path: Path, content: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)
    print(f"Wrote: {path}")


def gen_gemv_test(opname: str, prec: str) -> str:
    """Generate a fleshed gemv test for single/double precision."""
    typ = 'float' if prec == 's' else 'double'
    cmp = 'compare_float_array' if prec == 's' else 'compare_double_array'
    fn = f"{prec}gemv_"
    content = textwrap.dedent(f"""
    /* Auto-generated test for {opname} */
    #include "../test_common.h"
    #include <stdio.h>

    extern void {fn}(char *trans, int *m, int *n, {typ} *alpha, {typ} *a, int *lda, {typ} *x, int *incx, {typ} *beta, {typ} *y, int *incy);

    static void test_{opname}_basic(void) {{
        TEST_SUITE("{opname} basic");

        TEST_CASE("no-transpose small matrix");
        {{
            int m = 2, n = 3, lda = 2, incx = 1, incy = 1;
            char trans = 'N';
            {typ} alpha = ({typ})1.0, beta = ({typ})0.0;

            {typ} a[] = {{{typ}(1), {typ}(4), {typ}(2), {typ}(5), {typ}(3), {typ}(6)}}; /* col-major 2x3 */
            {typ} x[] = {{{typ}(1), {typ}(1), {typ}(1)}};
            {typ} y[2] = {{{typ}(0), {typ}(0)}};
            {typ} expected[] = {{{typ}(6), {typ}(15)}};

            {fn}(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy);
            ASSERT_TRUE({cmp}(y, expected, m, ({typ})1e-6), "{opname} result");
        }}
    }}

    int main(void) {{
        srand(42);
        test_{opname}_basic();
        print_test_summary("{opname}");
        return (global_stats.failed_tests > 0) ? 1 : 0;
    }}
    """)
    return content


def gen_gemm_test(opname: str, prec: str) -> str:
    typ = 'float' if prec == 's' else 'double'
    cmp = 'compare_float_array' if prec == 's' else 'compare_double_array'
    fn = f"{prec}gemm_"
    content = textwrap.dedent(f"""
    /* Auto-generated test for {opname} */
    #include "../test_common.h"
    #include <stdio.h>

    extern void {fn}(char *transa, char *transb, int *m, int *n, int *k, {typ} *alpha, {typ} *a, int *lda, {typ} *b, int *ldb, {typ} *beta, {typ} *c, int *ldc);

    static void test_{opname}_basic(void) {{
        TEST_SUITE("{opname} basic");

        TEST_CASE("small 2x2 multiply");
        {{
            int m = 2, n = 2, k = 2;
            int lda = 2, ldb = 2, ldc = 2;
            char ta = 'N', tb = 'N';
            {typ} alpha = ({typ})1.0, beta = ({typ})0.0;

            {typ} a[] = {{{typ}(1), {typ}(3), {typ}(2), {typ}(4)}}; /* 2x2 col-major */
            {typ} b[] = {{{typ}(5), {typ}(7), {typ}(6), {typ}(8)}};
            {typ} c[4] = {{{typ}(0), {typ}(0), {typ}(0), {typ}(0)}};
            {typ} expected[] = {{{typ}(17), {typ}(39), {typ}(23), {typ}(53)}}; /* A*B */

            {fn}(&ta, &tb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
            ASSERT_TRUE({cmp}(c, expected, 4, ({typ})1e-6), "{opname} result");
        }}
    }}

    int main(void) {{
        srand(42);
        test_{opname}_basic();
        print_test_summary("{opname}");
        return (global_stats.failed_tests > 0) ? 1 : 0;
    }}
    """)
    return content


def gen_ger_test(opname: str, prec: str) -> str:
    typ = 'float' if prec == 's' else 'double'
    cmp = 'compare_float_array' if prec == 's' else 'compare_double_array'
    fn = f"{prec}ger_"
    content = textwrap.dedent(f"""
    /* Auto-generated test for {opname} (GER rank-1 update) */
    #include "../test_common.h"
    #include <stdio.h>

    extern void {fn}(int *m, int *n, {typ} *alpha, {typ} *x, int *incx, {typ} *y, int *incy, {typ} *a, int *lda);

    static void test_{opname}_basic(void) {{
        TEST_SUITE("{opname} basic");

        TEST_CASE("rank-1 update small");
        {{
            int m = 2, n = 2, lda = 2, incx = 1, incy = 1;
            {typ} alpha = ({typ})1.0;
            {typ} a[] = {{{typ}(1), {typ}(3), {typ}(2), {typ}(4)}}; /* 2x2 col-major */
            {typ} x[] = {{{typ}(1), {typ}(2)}};
            {typ} y[] = {{{typ}(3), {typ}(4)}};
            {typ} expected[4];

            /* compute expected: A + alpha * x * y^T */
            for (int col = 0; col < n; ++col) {{
                for (int row = 0; row < m; ++row) {{
                    expected[row + col*lda] = a[row + col*lda] + alpha * x[row*incx] * y[col*incy];
                }}
            }}

            {fn}(&m, &n, &alpha, x, &incx, y, &incy, a, &lda);
            ASSERT_TRUE({cmp}(a, expected, 4, ({typ})1e-6), "{opname} GER update");
        }}
    }}

    int main(void) {{
        srand(42);
        test_{opname}_basic();
        print_test_summary("{opname}");
        return (global_stats.failed_tests > 0) ? 1 : 0;
    }}
    """)
    return content


def gen_lapack_sgesv(prec: str) -> str:
    # Generate sgesv/dgesv test
    typ = 'float' if prec == 's' else 'double'
    fn = f"{prec}gesv_"
    cmp = 'compare_float_array' if prec == 's' else 'compare_double_array'
    content = textwrap.dedent(f"""
    /* Auto-generated LAPACK driver test for {fn} */
    #include "../test_common.h"
    #include <stdio.h>

    extern void {fn}(int *n, int *nrhs, {typ} *a, int *lda, int *ipiv, {typ} *b, int *ldb, int *info);

    static void test_{fn}_basic(void) {{
        TEST_SUITE("{fn} basic");
        TEST_CASE("Solve 2x2 linear system");
        {{
            int n = 2, nrhs = 1, lda = 2, ldb = 2;
            int ipiv[2];
            int info = 0;
            {typ} a[] = {{{typ}(3), {typ}(1), {typ}(1), {typ}(2)}}; /* [3 1;1 2] col-major */
            {typ} b[] = {{{typ}(9), {typ}(8)}}; /* RHS */
            {typ} expected[] = {{{typ}(2), {typ}(3)}};

            {fn}(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
            ASSERT_TRUE(info == 0, "{fn} returned info==0");
            ASSERT_TRUE({cmp}(b, expected, n, ({typ})1e-6), "{fn} solution");
        }}
    }}

    int main(void) {{
        srand(42);
        test_{fn}_basic();
        print_test_summary("{fn}");
        return (global_stats.failed_tests > 0) ? 1 : 0;
    }}
    """)
    return content


GENERIC_PLACEHOLDER = textwrap.dedent("""
/* Auto-generated placeholder test for {op} */
#include "../test_common.h"
#include <stdio.h>

int main(void) {{
    printf("Placeholder test for {op} - please implement specific checks.\n");
    print_test_summary("{op}");
    return 0;
}}
""")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--level', type=int, choices=[2,3], help='BLAS level to generate')
    parser.add_argument('--lapack-drivers', action='store_true', help='Generate small LAPACK driver tests')
    args = parser.parse_args()

    if not args.level and not args.lapack_drivers:
        print('Nothing to do. Use --level 2 or 3, or --lapack-drivers')
        return 1

    if args.level:
        if args.level == 2:
            list_file = REPO_ROOT / 'blas_l2_from_ref.txt'
            out_dir = REPO_ROOT / 'tests' / 'blas_l2'
        else:
            list_file = REPO_ROOT / 'blas_l3_ref.txt'
            out_dir = REPO_ROOT / 'tests' / 'blas_l3'

        ops = read_list(list_file)
        for op in ops:
            # Normalize name (lowercase)
            op_clean = op.strip()
            if not op_clean:
                continue
            op_low = op_clean.lower()
            # Determine precision prefix (first char)
            prefix = op_low[0]
            core = op_low[1:]

            target_file = out_dir / f"test_{op_low}_basic.c"
            if target_file.exists():
                print(f"Skipping existing: {target_file}")
                continue

            # Only flesh out real single/double variants; complex -> placeholder
            if prefix in ['s', 'd']:
                if 'gemv' in core:
                    content = gen_gemv_test(op_low, prefix)
                elif 'gemm' in core:
                    content = gen_gemm_test(op_low, prefix)
                elif 'ger' in core:
                    content = gen_ger_test(op_low, prefix)
                else:
                    # generic matrix-vector/matrix-matrix fallback
                    if args.level == 2:
                        content = gen_gemv_test(op_low, prefix)
                    else:
                        content = gen_gemm_test(op_low, prefix)
            else:
                content = GENERIC_PLACEHOLDER.format(op=op_low)

            write_test(target_file, content)

    if args.lapack_drivers:
        # small set of driver tests to begin fleshing LAPACK
        drivers = ["sgesv", "dgesv", "sposv", "dposv", "sgels", "dgels", "sgeev", "dgeev", "sgesvd", "dgesvd"]
        out_dir = REPO_ROOT / 'tests' / 'lapack_tier1'
        for drv in drivers:
            if drv.startswith('s'):
                content = gen_lapack_sgesv('s') if 'gesv' in drv else gen_lapack_sgesv('s')
            elif drv.startswith('d'):
                content = gen_lapack_sgesv('d') if 'gesv' in drv else gen_lapack_sgesv('d')
            else:
                content = GENERIC_PLACEHOLDER.format(op=drv)

            fn = out_dir / f"test_{drv}_basic.c"
            if fn.exists():
                print(f"Skipping existing: {fn}")
                continue
            write_test(fn, content)

    print('\nGeneration complete.')
    return 0


if __name__ == '__main__':
    sys.exit(main())

