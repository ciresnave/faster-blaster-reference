
/* Test for dposv_ - Double precision symmetric positive-definite linear solve */
#include "../test_common.h"
#include <stdio.h>

extern void dposv_(char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info);

static void test_dposv__basic(void) {
    TEST_SUITE("dposv_ basic");
    TEST_CASE("Solve 2x2 SPD system");
    {
        /* A = [4 2; 2 3] (SPD), b = [2; 2] -> x = [0.25, 0.5] */
        char uplo = 'U';
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        double a[] = {4, 2, 2, 3}; /* col-major upper triangular SPD */
        double b[] = {2, 2};
        double expected[] = {0.25, 0.5};

        dposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "dposv_ returned info==0");
        ASSERT_TRUE(compare_double_array(b, expected, n, (double)1e-6), "dposv_ solution");
    }
    TEST_CASE("3x3 SPD diagonal system");
    {
        /* A = diag(2,3,4), b = [4; 9; 8] -> x = [2, 3, 2] */
        char uplo = 'U';
        int n = 3, nrhs = 1, lda = 3, ldb = 3, info = 0;
        double a[] = {2, 0, 0, 0, 3, 0, 0, 0, 4};
        double b[] = {4, 9, 8};
        double expected[] = {2.0, 3.0, 2.0};

        dposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "dposv_ 3x3 info==0");
        ASSERT_TRUE(compare_double_array(b, expected, n, (double)1e-6), "dposv_ 3x3 solution");
    }
}

int main(void) {
    srand(42);
    test_dposv__basic();
    print_test_summary("dposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

