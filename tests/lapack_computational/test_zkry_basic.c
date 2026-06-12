/* Test for zkry_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_zkry_basic(void) {
    TEST_SUITE("zkry_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        int lda = 1;
        double _Complex x[1] = {1.0 + 1.0 * _Complex_I};
        int incx = 1;
        double _Complex y[1] = {2.0 - 1.0 * _Complex_I};
        int incy = 1;
        int k = 0;
        double _Complex aky[1] = {0.0 + 0.0 * _Complex_I};
        int ldaky = 1;
        double rcond = 0.0;
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = 99;

        zkry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -1, "zkry_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        double _Complex a[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        int lda = 1;
        double _Complex x[2] = {1.0 + 2.0 * _Complex_I, 3.0 - 4.0 * _Complex_I};
        int incx = 1;
        double _Complex y[2] = {5.0 + 0.0 * _Complex_I, 6.0 + 1.0 * _Complex_I};
        int incy = 1;
        int k = 1;
        double _Complex aky[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        int ldaky = 2;
        double rcond = 0.0;
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = 99;

        zkry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -3, "zkry_ lda check returns -3");
    }

    TEST_CASE("rejects negative k");
    {
        int n = 1;
        double _Complex a[1] = {0.0 + 0.0 * _Complex_I};
        int lda = 1;
        double _Complex x[1] = {1.0 + 2.0 * _Complex_I};
        int incx = 1;
        double _Complex y[1] = {3.0 + 4.0 * _Complex_I};
        int incy = 1;
        int k = -1;
        double _Complex aky[1] = {0.0 + 0.0 * _Complex_I};
        int ldaky = 1;
        double rcond = 0.0;
        double _Complex work[1] = {0.0 + 0.0 * _Complex_I};
        int info = 99;

        zkry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, -7, "zkry_ negative k returns -7");
    }

    TEST_CASE("copies x into Krylov columns");
    {
        int n = 2;
        double _Complex a[4] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                                0.0 + 0.0 * _Complex_I};
        int lda = 2;
        double _Complex x[2] = {1.0 + 2.0 * _Complex_I, 3.0 - 4.0 * _Complex_I};
        int incx = 1;
        double _Complex y[2] = {5.0 + 0.0 * _Complex_I, 6.0 + 1.0 * _Complex_I};
        int incy = 1;
        int k = 3;
        double _Complex aky[6] = {9.0 - 1.0 * _Complex_I, 9.0 - 1.0 * _Complex_I, 9.0 - 1.0 * _Complex_I,
                                  9.0 - 1.0 * _Complex_I, 9.0 - 1.0 * _Complex_I, 9.0 - 1.0 * _Complex_I};
        int ldaky = 2;
        double rcond = 0.0;
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        int info = -1;
        double _Complex sentinel = 9.0 - 1.0 * _Complex_I;

        zkry_(&n, a, &lda, x, &incx, y, &incy, &k, aky, &ldaky, &rcond, work, &info);

        ASSERT_EQ_INT(info, 0, "zkry_ succeeds for valid inputs");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "zkry_ sets rcond to 1");
        ASSERT_TRUE(ieee_equal_complex_double(aky[0], x[0], 1.0e-12), "zkry_ stores x in first column row 0");
        ASSERT_TRUE(ieee_equal_complex_double(aky[1], x[1], 1.0e-12), "zkry_ stores x in first column row 1");
        ASSERT_TRUE(ieee_equal_complex_double(aky[2], x[0], 1.0e-12), "zkry_ stores x in second column row 0");
        ASSERT_TRUE(ieee_equal_complex_double(aky[3], x[1], 1.0e-12), "zkry_ stores x in second column row 1");
        ASSERT_TRUE(ieee_equal_complex_double(aky[4], sentinel, 1.0e-12), "zkry_ leaves extra columns untouched row 0");
        ASSERT_TRUE(ieee_equal_complex_double(aky[5], sentinel, 1.0e-12), "zkry_ leaves extra columns untouched row 1");
    }
}

int main(void) {
    srand(42);
    test_zkry_basic();
    print_test_summary("zkry_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
