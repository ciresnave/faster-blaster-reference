/* Test for zmatexp_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_zmatexp_basic(void) {
    TEST_SUITE("zmatexp_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        double _Complex a[1] = {(0.0 + (0.0 * _Complex_I))};
        int lda = 1;
        double _Complex expa[1] = {(9.0 + (1.0 * _Complex_I))};
        int ldexpa = 1;
        int info = 99;

        zmatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -1, "zmatexp_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        double _Complex a[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int lda = 1;
        double _Complex expa[4] = {(9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I)),
                                   (9.0 + (1.0 * _Complex_I))};
        int ldexpa = 2;
        int info = 99;

        zmatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -3, "zmatexp_ lda check returns -3");
    }

    TEST_CASE("rejects ldexpa smaller than n");
    {
        int n = 2;
        double _Complex a[4] = {0};
        int lda = 2;
        double _Complex expa[2] = {(9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I))};
        int ldexpa = 1;
        int info = 99;

        zmatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, -5, "zmatexp_ ldexpa check returns -5");
    }

    TEST_CASE("writes identity result for valid inputs");
    {
        int n = 2;
        double _Complex a[4] = {(1.0 + (1.0 * _Complex_I)), (3.0 + (0.0 * _Complex_I)), (2.0 + (0.0 * _Complex_I)),
                                (4.0 + (0.0 * _Complex_I))};
        int lda = 2;
        double _Complex expa[4] = {(9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I)),
                                   (9.0 + (1.0 * _Complex_I))};
        int ldexpa = 2;
        int info = -1;

        zmatexp_(&n, a, &lda, expa, &ldexpa, &info);

        ASSERT_EQ_INT(info, 0, "zmatexp_ succeeds for valid inputs");
        ASSERT_TRUE(ieee_equal_complex_double(expa[0], (1.0 + (0.0 * _Complex_I)), 1.0e-12),
                    "zmatexp_ writes identity at (0,0)");
        ASSERT_TRUE(ieee_equal_complex_double(expa[1], (0.0 + (0.0 * _Complex_I)), 1.0e-12),
                    "zmatexp_ writes zero at (1,0)");
        ASSERT_TRUE(ieee_equal_complex_double(expa[2], (0.0 + (0.0 * _Complex_I)), 1.0e-12),
                    "zmatexp_ writes zero at (0,1)");
        ASSERT_TRUE(ieee_equal_complex_double(expa[3], (1.0 + (0.0 * _Complex_I)), 1.0e-12),
                    "zmatexp_ writes identity at (1,1)");
    }
}

int main(void) {
    srand(42);
    test_zmatexp_basic();
    print_test_summary("zmatexp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
