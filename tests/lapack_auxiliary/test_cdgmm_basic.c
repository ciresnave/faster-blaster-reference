/* Test for cdgmm_ */
#include "../test_common.h"
#include <stdlib.h>

extern void cdgmm_(char *side, int *m, int *n, float _Complex *a, int *lda, float _Complex *x, int *incx,
                   float _Complex *c, int *ldc);

static float _Complex make_fc(float re, float im) {
    float _Complex value;
    __real__ value = re;
    __imag__ value = im;
    return value;
}

static void test_cdgmm_basic(void) {
    TEST_SUITE("cdgmm_ basic");

    TEST_CASE("left offset window with incx = -1 preserves guards");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int lda = 3;
        int incx = -1;
        int ldc = 3;
        float _Complex a_buf[] = {make_fc(11.0F, 1.0F), make_fc(1.0F, 1.0F), make_fc(2.0F, -1.0F), make_fc(9.0F, 0.0F),
                                  make_fc(3.0F, 2.0F),  make_fc(4.0F, 0.0F), make_fc(22.0F, -1.0F)};
        float _Complex x_buf[] = {make_fc(77.0F, 0.0F), make_fc(3.0F, 0.0F), make_fc(2.0F, 0.0F), make_fc(66.0F, 0.0F)};
        float _Complex c_buf[] = {make_fc(-1.0F, 0.0F),  make_fc(-10.0F, 1.0F), make_fc(-20.0F, 1.0F),
                                  make_fc(-30.0F, 1.0F), make_fc(-40.0F, 1.0F), make_fc(-50.0F, 1.0F),
                                  make_fc(-2.0F, 0.0F)};
        const float _Complex expected_a[] = {make_fc(11.0F, 1.0F), make_fc(1.0F, 1.0F), make_fc(2.0F, -1.0F),
                                             make_fc(9.0F, 0.0F),  make_fc(3.0F, 2.0F), make_fc(4.0F, 0.0F),
                                             make_fc(22.0F, -1.0F)};
        const float _Complex expected_x[] = {make_fc(77.0F, 0.0F), make_fc(3.0F, 0.0F), make_fc(2.0F, 0.0F),
                                             make_fc(66.0F, 0.0F)};
        const float _Complex expected_c[] = {make_fc(-1.0F, 0.0F),  make_fc(2.0F, 2.0F), make_fc(6.0F, -3.0F),
                                             make_fc(-30.0F, 1.0F), make_fc(6.0F, 4.0F), make_fc(12.0F, 0.0F),
                                             make_fc(-2.0F, 0.0F)};

        cdgmm_(&side, &m, &n, a_buf + 1, &lda, x_buf + 1, &incx, c_buf + 1, &ldc);
        ASSERT_TRUE(compare_complex_float_array_ieee(a_buf, expected_a, 7, 0.0F), "left input A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(x_buf, expected_x, 4, 0.0F), "left input X unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(c_buf, expected_c, 7, 1.0E-6F), "left offset output");
    }

    TEST_CASE("right negative stride scales columns and preserves guards");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int lda = 3;
        int incx = -1;
        int ldc = 3;
        float _Complex a_buf[] = {make_fc(11.0F, 1.0F), make_fc(1.0F, 1.0F), make_fc(2.0F, -1.0F), make_fc(9.0F, 0.0F),
                                  make_fc(3.0F, 0.0F),  make_fc(4.0F, 2.0F), make_fc(22.0F, -1.0F)};
        float _Complex x_buf[] = {make_fc(88.0F, 0.0F), make_fc(0.0F, 1.0F), make_fc(2.0F, 0.0F), make_fc(77.0F, 0.0F)};
        float _Complex c_buf[] = {make_fc(-1.0F, 0.0F),  make_fc(-10.0F, 1.0F), make_fc(-20.0F, 1.0F),
                                  make_fc(-30.0F, 1.0F), make_fc(-40.0F, 1.0F), make_fc(-50.0F, 1.0F),
                                  make_fc(-2.0F, 0.0F)};
        const float _Complex expected_c[] = {make_fc(-1.0F, 0.0F),  make_fc(2.0F, 2.0F), make_fc(4.0F, -2.0F),
                                             make_fc(-30.0F, 1.0F), make_fc(0.0F, 3.0F), make_fc(-2.0F, 4.0F),
                                             make_fc(-2.0F, 0.0F)};

        cdgmm_(&side, &m, &n, a_buf + 1, &lda, x_buf + 1, &incx, c_buf + 1, &ldc);
        ASSERT_TRUE(compare_complex_float_array_ieee(c_buf, expected_c, 7, 1.0E-6F), "right negative incx output");
    }

    TEST_CASE("invalid side and zero incx preserve output");
    {
        char side = 'Q';
        int m = 2;
        int n = 2;
        int lda = 2;
        int incx = 1;
        int ldc = 2;
        float _Complex a[4] = {make_fc(1.0F, 0.0F), make_fc(2.0F, 0.0F), make_fc(3.0F, 0.0F), make_fc(4.0F, 0.0F)};
        float _Complex x[2] = {make_fc(5.0F, 0.0F), make_fc(6.0F, 0.0F)};
        float _Complex c[] = {make_fc((float)NAN, 1.0F), make_fc(-7.0F, 0.0F), make_fc((float)INFINITY, -2.0F),
                              make_fc(-8.0F, 0.0F)};
        const float _Complex expected_c[] = {make_fc((float)NAN, 1.0F), make_fc(-7.0F, 0.0F),
                                             make_fc((float)INFINITY, -2.0F), make_fc(-8.0F, 0.0F)};

        cdgmm_(&side, &m, &n, a, &lda, x, &incx, c, &ldc);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected_c, 4, 0.0F), "invalid side preserves output");

        side = 'L';
        incx = 0;
        cdgmm_(&side, &m, &n, a, &lda, x, &incx, c, &ldc);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected_c, 4, 0.0F), "zero incx preserves output");
    }

    TEST_CASE("non-positive dimensions with NULL inputs leave output unchanged");
    {
        char side = 'L';
        int m = 0;
        int n = 2;
        int lda = 1;
        int incx = 1;
        int ldc = 1;
        float _Complex c[] = {make_fc((float)NAN, 1.0F), make_fc(-7.0F, 0.0F)};
        const float _Complex expected_c[] = {make_fc((float)NAN, 1.0F), make_fc(-7.0F, 0.0F)};

        cdgmm_(&side, &m, &n, NULL, &lda, NULL, &incx, c, &ldc);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected_c, 2, 0.0F), "zero dimension preserves output");
    }
}

int main(void) {
    srand(42);
    test_cdgmm_basic();
    print_test_summary("cdgmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
