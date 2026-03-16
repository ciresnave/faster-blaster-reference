/* Test for sgesv_ - solve a general linear system (single precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);

static void test_sgesv_input_validation(void) {
    TEST_SUITE("sgesv_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, nrhs = 1, lda = 1, ldb = 1, info = 0;
        float a[1] = {1.0f};
        float b[1] = {1.0f};
        int ipiv[1] = {0};
        sgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "sgesv_: n=-1 gives info < 0");
    }
    TEST_CASE("nrhs < 0 gives info < 0");
    {
        int n = 1, nrhs = -1, lda = 1, ldb = 1, info = 0;
        float a[1] = {1.0f};
        float b[1] = {1.0f};
        int ipiv[1] = {0};
        sgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "sgesv_: nrhs=-1 gives info < 0");
    }
}

static void test_sgesv_2x2_solve(void) {
    TEST_SUITE("sgesv_ 2x2 system solve");
    TEST_CASE("Solve [2 1; 1 3]*x = [5; 7] -> x = [1.6, 1.8]");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        /* col-major: col0=[2,1], col1=[1,3] represents matrix [2 1; 1 3] */
        float a[4] = {2.0f, 1.0f, 1.0f, 3.0f};
        float b[2] = {5.0f, 7.0f};
        int ipiv[2] = {0, 0};
        sgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "sgesv_: 2x2 solve returns info=0");
        ASSERT_EQ_FLT(b[0], 1.6f, 1e-5f, "sgesv_: x[0] = 1.6");
        ASSERT_EQ_FLT(b[1], 1.8f, 1e-5f, "sgesv_: x[1] = 1.8");
    }
}

int main(void) {
    srand(42);
    test_sgesv_input_validation();
    test_sgesv_2x2_solve();
    print_test_summary("sgesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
