/* Test for cgesv_ - solve a complex linear system (single precision complex) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void cgesv_(int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb, int *info);

static void test_cgesv_input_validation(void) {
    TEST_SUITE("cgesv_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, nrhs = 1, lda = 1, ldb = 1, info = 0;
        float _Complex a[1] = {1.0f};
        float _Complex b[1] = {1.0f};
        int ipiv[1] = {0};
        cgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "cgesv_: n=-1 gives info < 0");
    }
}

static void test_cgesv_diagonal_solve(void) {
    TEST_SUITE("cgesv_ diagonal complex solve");
    TEST_CASE("Solve diag(2,3)*x = (2,3) -> x = (1,1)");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        /* col-major diagonal matrix: [2, 0; 0, 3] (real scalars init complex with imag=0) */
        float _Complex a[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float _Complex b[2] = {2.0f, 3.0f};
        int ipiv[2] = {0, 0};
        cgesv_(&n, &nrhs, a, &lda, ipiv, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "cgesv_: diagonal solve returns info=0");
        ASSERT_EQ_FLT(crealf(b[0]), 1.0f, 1e-5f, "cgesv_: x[0] real = 1.0");
        ASSERT_EQ_FLT(cimagf(b[0]), 0.0f, 1e-5f, "cgesv_: x[0] imag = 0.0");
        ASSERT_EQ_FLT(crealf(b[1]), 1.0f, 1e-5f, "cgesv_: x[1] real = 1.0");
        ASSERT_EQ_FLT(cimagf(b[1]), 0.0f, 1e-5f, "cgesv_: x[1] imag = 0.0");
    }
}

int main(void) {
    srand(42);
    test_cgesv_input_validation();
    test_cgesv_diagonal_solve();
    print_test_summary("cgesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
