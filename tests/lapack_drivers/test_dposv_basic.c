/* Test for dposv_ - solve symmetric positive definite system (double precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dposv_(char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info);

static void test_dposv_input_validation(void) {
    TEST_SUITE("dposv_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, nrhs = 1, lda = 1, ldb = 1, info = 0;
        double a[1] = {1.0};
        double b[1] = {1.0};
        char uplo = 'U';
        dposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "dposv_: n=-1 gives info < 0");
    }
}

static void test_dposv_spd_solve(void) {
    TEST_SUITE("dposv_ SPD solve");
    TEST_CASE("Solve [5 1; 1 5]*x = [6; 6] -> x = [1.0, 1.0]");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        double a[4] = {5.0, 0.0, 1.0, 5.0};
        double b[2] = {6.0, 6.0};
        char uplo = 'U';
        dposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "dposv_: SPD solve returns info=0");
        ASSERT_EQ_DBL(b[0], 1.0, 1e-12, "dposv_: x[0] = 1.0");
        ASSERT_EQ_DBL(b[1], 1.0, 1e-12, "dposv_: x[1] = 1.0");
    }
}

int main(void) {
    srand(42);
    test_dposv_input_validation();
    test_dposv_spd_solve();
    print_test_summary("dposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
