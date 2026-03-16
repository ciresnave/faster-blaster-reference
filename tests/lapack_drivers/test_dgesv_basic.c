/* Test for dgesv_ - solve a general linear system (double precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info);

static void test_dgesv_input_validation(void) {
    TEST_SUITE("dgesv_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, nrhs = 1, lda = 1, ldb = 1, info = 0;
        double a[1] = {1.0};
        double b[1] = {1.0};
        int ipiv[1] = {0};
        dgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "dgesv_: n=-1 gives info < 0");
    }
    TEST_CASE("nrhs < 0 gives info < 0");
    {
        int n = 1, nrhs = -1, lda = 1, ldb = 1, info = 0;
        double a[1] = {1.0};
        double b[1] = {1.0};
        int ipiv[1] = {0};
        dgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "dgesv_: nrhs=-1 gives info < 0");
    }
}

static void test_dgesv_2x2_solve(void) {
    TEST_SUITE("dgesv_ 2x2 system solve");
    TEST_CASE("Solve [2 1; 1 3]*x = [5; 7] -> x = [1.6, 1.8]");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        double a[4] = {2.0, 1.0, 1.0, 3.0};
        double b[2] = {5.0, 7.0};
        int ipiv[2] = {0, 0};
        dgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "dgesv_: 2x2 solve returns info=0");
        ASSERT_EQ_DBL(b[0], 1.6, 1e-12, "dgesv_: x[0] = 1.6");
        ASSERT_EQ_DBL(b[1], 1.8, 1e-12, "dgesv_: x[1] = 1.8");
    }
}

int main(void) {
    srand(42);
    test_dgesv_input_validation();
    test_dgesv_2x2_solve();
    print_test_summary("dgesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
