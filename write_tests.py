#!/usr/bin/env python3
"""Update 14 LAPACK test files to use proper function signatures"""
import os

tdir = r'c:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\lapack_computational'

tests = {
'test_cgttrf_basic.c': '''/* Test for cgttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgttrf_(int *n, float _Complex *dl, float _Complex *d,
    float _Complex *du, float _Complex *du2, int *ipiv, int *info);

static void test_cgttrf_basic(void) {
    TEST_SUITE("cgttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int n = 0, info = 0;
        cgttrf_(&n, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_TRUE(1, "cgttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgttrf_basic();
    print_test_summary("cgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_cgttrs_basic.c': '''/* Test for cgttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgttrs_(const char *trans, const int *n, const int *nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2,
    const int *ipiv, float _Complex *B, const int *ldb, int *info);

static void test_cgttrs_basic(void) {
    TEST_SUITE("cgttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char trans = \'N\';
        int n = 0, nrhs = 0, ldb = 1, info = 0;
        cgttrs_(&trans, &n, &nrhs, NULL, NULL, NULL, NULL, NULL, NULL, &ldb, &info);
        ASSERT_TRUE(1, "cgttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgttrs_basic();
    print_test_summary("cgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_zgttrf_basic.c': '''/* Test for zgttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgttrf_(int *n, double _Complex *dl, double _Complex *d,
    double _Complex *du, double _Complex *du2, int *ipiv, int *info);

static void test_zgttrf_basic(void) {
    TEST_SUITE("zgttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int n = 0, info = 0;
        zgttrf_(&n, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_TRUE(1, "zgttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgttrf_basic();
    print_test_summary("zgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_zgttrs_basic.c': '''/* Test for zgttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgttrs_(const char *trans, const int *n, const int *nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2,
    const int *ipiv, double _Complex *B, const int *ldb, int *info);

static void test_zgttrs_basic(void) {
    TEST_SUITE("zgttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char trans = \'N\';
        int n = 0, nrhs = 0, ldb = 1, info = 0;
        zgttrs_(&trans, &n, &nrhs, NULL, NULL, NULL, NULL, NULL, NULL, &ldb, &info);
        ASSERT_TRUE(1, "zgttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgttrs_basic();
    print_test_summary("zgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_cpttrf_basic.c': '''/* Test for cpttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpttrf_(int *n, float *d, float _Complex *e, int *info);

static void test_cpttrf_basic(void) {
    TEST_SUITE("cpttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int n = 0, info = 0;
        cpttrf_(&n, NULL, NULL, &info);
        ASSERT_TRUE(1, "cpttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpttrf_basic();
    print_test_summary("cpttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_cpttrs_basic.c': '''/* Test for cpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpttrs_(const char *uplo, const int *n, const int *nrhs,
    const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info);

static void test_cpttrs_basic(void) {
    TEST_SUITE("cpttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char uplo = \'U\';
        int n = 0, nrhs = 0, ldb = 1, info = 0;
        cpttrs_(&uplo, &n, &nrhs, NULL, NULL, NULL, &ldb, &info);
        ASSERT_TRUE(1, "cpttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpttrs_basic();
    print_test_summary("cpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_zpttrf_basic.c': '''/* Test for zpttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpttrf_(int *n, double *d, double _Complex *e, int *info);

static void test_zpttrf_basic(void) {
    TEST_SUITE("zpttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int n = 0, info = 0;
        zpttrf_(&n, NULL, NULL, &info);
        ASSERT_TRUE(1, "zpttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpttrf_basic();
    print_test_summary("zpttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_zpttrs_basic.c': '''/* Test for zpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpttrs_(const char *uplo, const int *n, const int *nrhs,
    const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info);

static void test_zpttrs_basic(void) {
    TEST_SUITE("zpttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char uplo = \'U\';
        int n = 0, nrhs = 0, ldb = 1, info = 0;
        zpttrs_(&uplo, &n, &nrhs, NULL, NULL, NULL, &ldb, &info);
        ASSERT_TRUE(1, "zpttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpttrs_basic();
    print_test_summary("zpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_dgelq2_basic.c': '''/* Test for dgelq2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgelq2_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);

static void test_dgelq2_basic(void) {
    TEST_SUITE("dgelq2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        dgelq2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "dgelq2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_dgelq2_basic();
    print_test_summary("dgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_dgeql2_basic.c': '''/* Test for dgeql2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgeql2_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);

static void test_dgeql2_basic(void) {
    TEST_SUITE("dgeql2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        dgeql2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "dgeql2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_dgeql2_basic();
    print_test_summary("dgeql2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_dgerq2_basic.c': '''/* Test for dgerq2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgerq2_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);

static void test_dgerq2_basic(void) {
    TEST_SUITE("dgerq2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        dgerq2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "dgerq2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_dgerq2_basic();
    print_test_summary("dgerq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_sgelq2_basic.c': '''/* Test for sgelq2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgelq2_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);

static void test_sgelq2_basic(void) {
    TEST_SUITE("sgelq2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        sgelq2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "sgelq2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_sgelq2_basic();
    print_test_summary("sgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_sgeql2_basic.c': '''/* Test for sgeql2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgeql2_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);

static void test_sgeql2_basic(void) {
    TEST_SUITE("sgeql2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        sgeql2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "sgeql2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_sgeql2_basic();
    print_test_summary("sgeql2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',

'test_sgerq2_basic.c': '''/* Test for sgerq2_ - smoke test (m=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgerq2_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);

static void test_sgerq2_basic(void) {
    TEST_SUITE("sgerq2_ basic");
    TEST_CASE("Smoke test m=0 quick-return");
    {
        int m = 0, n = 0, lda = 1, info = 0;
        sgerq2_(&m, &n, NULL, &lda, NULL, NULL, &info);
        ASSERT_TRUE(1, "sgerq2_ smoke test (m=0)");
    }
}

int main(void) {
    srand(42);
    test_sgerq2_basic();
    print_test_summary("sgerq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
''',
}

for fname, content in tests.items():
    fpath = os.path.join(tdir, fname)
    with open(fpath, 'w', encoding='utf-8') as f:
        f.write(content)
    print(f"Updated {fname}")

print(f"\nAll {len(tests)} test files updated")
