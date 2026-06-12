/* Test for ckry_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_ckry_basic(void) {
    TEST_SUITE("ckry_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        float _Complex a[1] = {0.0f + 0.0f * _Complex_I};
        int lda = 1;
        float _Complex x[1] = {1.0f + 1.0f * _Complex_I};
        int incx = 1;
        float _Complex y[1] = {2.0f - 1.0f * _Complex_I};
        int incy = 1;
        int k = 0;
        float _Complex aky[1] = {0.0f + 0.0f * _Complex_I};
        int ldaky = 1;
        float rcond = 0.0f;
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};
        int info = 99;

        ckry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -1, "ckry_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        float _Complex a[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        int lda = 1;
        float _Complex x[2] = {1.0f + 2.0f * _Complex_I, 3.0f - 4.0f * _Complex_I};
        int incx = 1;
        float _Complex y[2] = {5.0f + 0.0f * _Complex_I, 6.0f + 1.0f * _Complex_I};
        int incy = 1;
        int k = 1;
        float _Complex aky[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        int ldaky = 2;
        float rcond = 0.0f;
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};
        int info = 99;

        ckry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -3, "ckry_ lda check returns -3");
    }

    TEST_CASE("rejects negative k");
    {
        int n = 1;
        float _Complex a[1] = {0.0f + 0.0f * _Complex_I};
        int lda = 1;
        float _Complex x[1] = {1.0f + 2.0f * _Complex_I};
        int incx = 1;
        float _Complex y[1] = {3.0f + 4.0f * _Complex_I};
        int incy = 1;
        int k = -1;
        float _Complex aky[1] = {0.0f + 0.0f * _Complex_I};
        int ldaky = 1;
        float rcond = 0.0f;
        float _Complex work[1] = {0.0f + 0.0f * _Complex_I};
        int info = 99;

        ckry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -7, "ckry_ negative k returns -7");
    }

    TEST_CASE("copies x into Krylov columns");
    {
        int n = 2;
        float _Complex a[4] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I,
                               0.0f + 0.0f * _Complex_I};
        int lda = 2;
        float _Complex x[2] = {1.0f + 2.0f * _Complex_I, 3.0f - 4.0f * _Complex_I};
        int incx = 1;
        float _Complex y[2] = {5.0f + 0.0f * _Complex_I, 6.0f + 1.0f * _Complex_I};
        int incy = 1;
        int k = 3;
        float _Complex aky[6] = {9.0f - 1.0f * _Complex_I, 9.0f - 1.0f * _Complex_I, 9.0f - 1.0f * _Complex_I,
                                 9.0f - 1.0f * _Complex_I, 9.0f - 1.0f * _Complex_I, 9.0f - 1.0f * _Complex_I};
        int ldaky = 2;
        float rcond = 0.0f;
        float _Complex work[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        int info = -1;
        float _Complex sentinel = 9.0f - 1.0f * _Complex_I;

        ckry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, 0, "ckry_ succeeds for valid inputs");
        ASSERT_EQ_FLT(rcond, 1.0f, 1.0e-6f, "ckry_ sets rcond to 1");
        ASSERT_TRUE(ieee_equal_complex_float(aky[0], x[0], 1.0e-6f), "ckry_ stores x in first column row 0");
        ASSERT_TRUE(ieee_equal_complex_float(aky[1], x[1], 1.0e-6f), "ckry_ stores x in first column row 1");
        ASSERT_TRUE(ieee_equal_complex_float(aky[2], x[0], 1.0e-6f), "ckry_ stores x in second column row 0");
        ASSERT_TRUE(ieee_equal_complex_float(aky[3], x[1], 1.0e-6f), "ckry_ stores x in second column row 1");
        ASSERT_TRUE(ieee_equal_complex_float(aky[4], sentinel, 1.0e-6f), "ckry_ leaves extra columns untouched row 0");
        ASSERT_TRUE(ieee_equal_complex_float(aky[5], sentinel, 1.0e-6f), "ckry_ leaves extra columns untouched row 1");
    }
}

int main(void) {
    srand(42);
    test_ckry_basic();
    print_test_summary("ckry_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
