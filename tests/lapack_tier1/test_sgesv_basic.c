/*
 * test_sgesv_basic.c - Basic SGESV driver test (solve Ax = b)
 */

#include "../test_common.h"
#include <stdio.h>


/* Fortran-style LAPACK entry (single precision) */
extern void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);

static void test_sgesv_simple(void) {
    TEST_SUITE("SGESV Basic Test");

    TEST_CASE("SGESV: Solve 2x2 system");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2;
        int ipiv[2];
        int info = 0;
        float a[] = {3.0f, 1.0f, 1.0f, 2.0f}; /* column-major [3 1; 1 2] */
        float b[] = {9.0f, 8.0f};             /* RHS vector */
        float expected[] = {2.0f, 3.0f};      /* solution x = [2,3] */

        sgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "SGESV returned info==0");
        ASSERT_TRUE(compare_float_array(b, expected, n, 1e-6f), "SGESV solution");
    }
}

int main(void) {
    srand(42);
    test_sgesv_simple();
    print_test_summary("SGESV Basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

