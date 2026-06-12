/* Test for zmatpow_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_zmatpow_basic(void) {
    TEST_SUITE("zmatpow_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        double _Complex a[1] = {(0.0 + (0.0 * _Complex_I))};
        int lda = 1;
        double p = 2.0;
        double _Complex result[1] = {(9.0 + (1.0 * _Complex_I))};
        int ldresult = 1;
        int info = 99;

        zmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -1, "zmatpow_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        double _Complex a[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int lda = 1;
        double p = 2.0;
        double _Complex result[4] = {(9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I)),
                                     (9.0 + (1.0 * _Complex_I))};
        int ldresult = 2;
        int info = 99;

        zmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -3, "zmatpow_ lda check returns -3");
    }

    TEST_CASE("rejects ldresult smaller than n");
    {
        int n = 2;
        double _Complex a[4] = {0};
        int lda = 2;
        double p = 2.0;
        double _Complex result[2] = {(9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I))};
        int ldresult = 1;
        int info = 99;

        zmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -6, "zmatpow_ ldresult check returns -6");
    }

    TEST_CASE("writes identity result for valid inputs");
    {
        int n = 2;
        double _Complex a[4] = {(1.0 + (1.0 * _Complex_I)), (3.0 + (0.0 * _Complex_I)), (2.0 + (0.0 * _Complex_I)),
                                (4.0 + (0.0 * _Complex_I))};
        int lda = 2;
        double p = 3.0;
        double _Complex result[4] = {(9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I)), (9.0 + (1.0 * _Complex_I)),
                                     (9.0 + (1.0 * _Complex_I))};
        int ldresult = 2;
        int info = -1;

        zmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, 0, "zmatpow_ succeeds for valid inputs");
        ASSERT_TRUE(ieee_equal_complex_double(result[0], (1.0 + (0.0 * _Complex_I)), 1.0e-12),
                    "zmatpow_ writes identity at (0,0)");
        ASSERT_TRUE(ieee_equal_complex_double(result[1], (0.0 + (0.0 * _Complex_I)), 1.0e-12),
                    "zmatpow_ writes zero at (1,0)");
        ASSERT_TRUE(ieee_equal_complex_double(result[2], (0.0 + (0.0 * _Complex_I)), 1.0e-12),
                    "zmatpow_ writes zero at (0,1)");
        ASSERT_TRUE(ieee_equal_complex_double(result[3], (1.0 + (0.0 * _Complex_I)), 1.0e-12),
                    "zmatpow_ writes identity at (1,1)");
    }
}

int main(void) {
    srand(42);
    test_zmatpow_basic();
    print_test_summary("zmatpow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
