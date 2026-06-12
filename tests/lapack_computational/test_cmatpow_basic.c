/* Test for cmatpow_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_cmatpow_basic(void) {
    TEST_SUITE("cmatpow_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        float _Complex a[1] = {(0.0F + (0.0F * _Complex_I))};
        int lda = 1;
        float p = 2.0F;
        float _Complex result[1] = {(9.0F + (1.0F * _Complex_I))};
        int ldresult = 1;
        int info = 99;

        cmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -1, "cmatpow_ negative n returns -1");
    }

    TEST_CASE("rejects lda smaller than n");
    {
        int n = 2;
        float _Complex a[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        int lda = 1;
        float p = 2.0F;
        float _Complex result[4] = {(9.0F + (1.0F * _Complex_I)), (9.0F + (1.0F * _Complex_I)),
                                    (9.0F + (1.0F * _Complex_I)), (9.0F + (1.0F * _Complex_I))};
        int ldresult = 2;
        int info = 99;

        cmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -3, "cmatpow_ lda check returns -3");
    }

    TEST_CASE("rejects ldresult smaller than n");
    {
        int n = 2;
        float _Complex a[4] = {0};
        int lda = 2;
        float p = 2.0F;
        float _Complex result[2] = {(9.0F + (1.0F * _Complex_I)), (9.0F + (1.0F * _Complex_I))};
        int ldresult = 1;
        int info = 99;

        cmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, -6, "cmatpow_ ldresult check returns -6");
    }

    TEST_CASE("writes identity result for valid inputs");
    {
        int n = 2;
        float _Complex a[4] = {(1.0F + (1.0F * _Complex_I)), (3.0F + (0.0F * _Complex_I)), (2.0F + (0.0F * _Complex_I)),
                               (4.0F + (0.0F * _Complex_I))};
        int lda = 2;
        float p = 3.0F;
        float _Complex result[4] = {(9.0F + (1.0F * _Complex_I)), (9.0F + (1.0F * _Complex_I)),
                                    (9.0F + (1.0F * _Complex_I)), (9.0F + (1.0F * _Complex_I))};
        int ldresult = 2;
        int info = -1;

        cmatpow_(&n, a, &lda, &p, result, &ldresult, &info);

        ASSERT_EQ_INT(info, 0, "cmatpow_ succeeds for valid inputs");
        ASSERT_TRUE(ieee_equal_complex_float(result[0], (1.0F + (0.0F * _Complex_I)), 1.0e-6F),
                    "cmatpow_ writes identity at (0,0)");
        ASSERT_TRUE(ieee_equal_complex_float(result[1], (0.0F + (0.0F * _Complex_I)), 1.0e-6F),
                    "cmatpow_ writes zero at (1,0)");
        ASSERT_TRUE(ieee_equal_complex_float(result[2], (0.0F + (0.0F * _Complex_I)), 1.0e-6F),
                    "cmatpow_ writes zero at (0,1)");
        ASSERT_TRUE(ieee_equal_complex_float(result[3], (1.0F + (0.0F * _Complex_I)), 1.0e-6F),
                    "cmatpow_ writes identity at (1,1)");
    }
}

int main(void) {
    srand(42);
    test_cmatpow_basic();
    print_test_summary("cmatpow_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
