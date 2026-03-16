/* Test for zgesv_ - solve a complex linear system (double precision complex) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zgesv_(int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb, int *info);

static void test_zgesv_input_validation(void) {
    TEST_SUITE("zgesv_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, nrhs = 1, lda = 1, ldb = 1, info = 0;
        double _Complex a[1] = {1.0};
        double _Complex b[1] = {1.0};
        int ipiv[1] = {0};
        zgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "zgesv_: n=-1 gives info < 0");
    }
}

static void test_zgesv_diagonal_solve(void) {
    TEST_SUITE("zgesv_ diagonal complex solve");
    TEST_CASE("Solve diag(2,3)*x = (2,3) -> x = (1,1)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        double _Complex a[4] = {2.0, 0.0, 0.0, 3.0};
        double _Complex b[2] = {2.0, 3.0};
        int ipiv[2] = {0, 0};
        zgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zgesv_: diagonal solve returns info=0");
        ASSERT_EQ_DBL(creal(b[0]), 1.0, 1e-12, "zgesv_: x[0] real = 1.0");
        ASSERT_EQ_DBL(cimag(b[0]), 0.0, 1e-12, "zgesv_: x[0] imag = 0.0");
        ASSERT_EQ_DBL(creal(b[1]), 1.0, 1e-12, "zgesv_: x[1] real = 1.0");
        ASSERT_EQ_DBL(cimag(b[1]), 0.0, 1e-12, "zgesv_: x[1] imag = 0.0");
    }
}

int main(void) {
    srand(42);
    test_zgesv_input_validation();
    test_zgesv_diagonal_solve();
    print_test_summary("zgesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
