
/* Test for sposv_ - Single precision symmetric positive-definite linear solve */
#include "../test_common.h"
#include <stdio.h>

extern void sposv_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);

static void test_sposv__basic(void) {
    TEST_SUITE("sposv_ basic");
    TEST_CASE("Solve 2x2 SPD system");
    {
        /* A = [4 2; 2 3] (SPD), b = [2; 2] -> x = [0.25, 0.5] */
        char uplo = 'U';
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        float a[] = {4.0f, 2.0f, 2.0f, 3.0f};
        float b[] = {2.0f, 2.0f};
        float expected[] = {0.25f, 0.5f};

        sposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "sposv_ returned info==0");
        ASSERT_TRUE(compare_float_array(b, expected, n, (float)1e-5), "sposv_ solution");
    }
    TEST_CASE("3x3 SPD identity system");
    {
        /* A = I, b = [1; 2; 3] -> x = [1; 2; 3] */
        char uplo = 'U';
        int n = 3, nrhs = 1, lda = 3, ldb = 3, info = 0;
        float a[] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
        float b[] = {1.0f, 2.0f, 3.0f};
        float expected[] = {1.0f, 2.0f, 3.0f};

        sposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "sposv_ 3x3 info==0");
        ASSERT_TRUE(compare_float_array(b, expected, n, (float)1e-5), "sposv_ 3x3 solution");
    }
}

int main(void) {
    srand(42);
    test_sposv__basic();
    print_test_summary("sposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

