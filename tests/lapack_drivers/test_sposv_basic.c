/* Test for sposv_ - solve symmetric positive definite system (single precision) */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sposv_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);

static void test_sposv_input_validation(void) {
    TEST_SUITE("sposv_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        int n = -1, nrhs = 1, lda = 1, ldb = 1, info = 0;
        float a[1] = {1.0f};
        float b[1] = {1.0f};
        char uplo = 'U';
        sposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);
        ASSERT_TRUE(info < 0, "sposv_: n=-1 gives info < 0");
    }
}

static void test_sposv_spd_solve(void) {
    TEST_SUITE("sposv_ SPD solve");
    TEST_CASE("Solve [5 1; 1 5]*x = [6; 6] -> x = [1.0, 1.0]");
    {
        int n = 2, nrhs = 1, lda = 2, ldb = 2, info = 0;
        /* col-major upper triangle for [5,1;1,5]: a[0]=5, a[2]=1, a[3]=5, a[1]=ignored */
        float a[4] = {5.0f, 0.0f, 1.0f, 5.0f};
        float b[2] = {6.0f, 6.0f};
        char uplo = 'U';
        sposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "sposv_: SPD solve returns info=0");
        /* 5*1 + 1*1 = 6, 1*1 + 5*1 = 6 => x = [1,1] */
        ASSERT_EQ_FLT(b[0], 1.0f, 1e-5f, "sposv_: x[0] = 1.0");
        ASSERT_EQ_FLT(b[1], 1.0f, 1e-5f, "sposv_: x[1] = 1.0");
    }
}

int main(void) {
    srand(42);
    test_sposv_input_validation();
    test_sposv_spd_solve();
    print_test_summary("sposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
