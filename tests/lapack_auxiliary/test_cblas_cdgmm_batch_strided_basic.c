#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_cdgmm_batch_strided(char side, int m, int n,
                                      const float _Complex *a, int lda,
                                      long long stride_a,
                                      const float _Complex *x, int incx,
                                      long long stride_x, float _Complex *b,
                                      int ldb, long long stride_b,
                                      int batch_count);

static void test_cblas_cdgmm_batch_strided_basic(void) {
    TEST_SUITE("cblas_cdgmm_batch_strided basic");

    TEST_CASE("left strided offset windows with incx = -1 preserve guards");
    {
        const float _Complex a_buf[] = {
            fc(11.0F, 1.0F),
            fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(9.0F, 0.0F), fc(3.0F, 2.0F),
            fc(4.0F, 0.0F), fc(8.0F, 0.0F), fc(7.0F, 0.0F),
            fc(1.0F, -2.0F), fc(2.0F, 3.0F), fc(6.0F, 0.0F), fc(3.0F, -1.0F),
            fc(4.0F, 1.0F), fc(5.0F, 0.0F), fc(22.0F, -1.0F)
        };
        const float _Complex x_buf[] = {
            fc(77.0F, 0.0F), fc(3.0F, 0.0F), fc(2.0F, 0.0F),
            fc(66.0F, 0.0F), fc(5.0F, 0.0F), fc(4.0F, 0.0F), fc(55.0F, 0.0F)
        };
        float _Complex b_buf[] = {
            fc(-1.0F, 0.0F),
            fc(-10.0F, 1.0F), fc(-20.0F, 1.0F), fc(-30.0F, 1.0F),
            fc(-40.0F, 1.0F), fc(-50.0F, 1.0F), fc(-60.0F, 1.0F),
            fc(-70.0F, 1.0F), fc(-80.0F, 1.0F), fc(-90.0F, 1.0F),
            fc(-100.0F, 1.0F), fc(-110.0F, 1.0F), fc(-120.0F, 1.0F),
            fc(-130.0F, 1.0F), fc(-2.0F, 0.0F)
        };
        const float _Complex expected_a[] = {
            fc(11.0F, 1.0F),
            fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(9.0F, 0.0F), fc(3.0F, 2.0F),
            fc(4.0F, 0.0F), fc(8.0F, 0.0F), fc(7.0F, 0.0F),
            fc(1.0F, -2.0F), fc(2.0F, 3.0F), fc(6.0F, 0.0F), fc(3.0F, -1.0F),
            fc(4.0F, 1.0F), fc(5.0F, 0.0F), fc(22.0F, -1.0F)
        };
        const float _Complex expected_x[] = {
            fc(77.0F, 0.0F), fc(3.0F, 0.0F), fc(2.0F, 0.0F),
            fc(66.0F, 0.0F), fc(5.0F, 0.0F), fc(4.0F, 0.0F), fc(55.0F, 0.0F)
        };
        const float _Complex expected_b[] = {
            fc(-1.0F, 0.0F),
            fc(2.0F, 2.0F), fc(6.0F, -3.0F), fc(-30.0F, 1.0F),
            fc(6.0F, 4.0F), fc(12.0F, 0.0F), fc(-60.0F, 1.0F),
            fc(-70.0F, 1.0F), fc(4.0F, -8.0F), fc(10.0F, 15.0F),
            fc(-100.0F, 1.0F), fc(12.0F, -4.0F), fc(20.0F, 5.0F),
            fc(-130.0F, 1.0F), fc(-2.0F, 0.0F)
        };

        cblas_cdgmm_batch_strided('L', 2, 2, a_buf + 1, 3, 7, x_buf + 1, -1, 3,
                                  b_buf + 1, 3, 7, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(a_buf, expected_a, 15, 0.0F),
                    "cblas_cdgmm_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(x_buf, expected_x, 7, 0.0F),
                    "cblas_cdgmm_batch_strided offset X unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(b_buf, expected_b, 15, 1.0E-6F),
                    "cblas_cdgmm_batch_strided offset output");
    }

    TEST_CASE("right strided batches update every matrix");
    {
        const float _Complex a_buf[] = {
            fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(9.0F, 0.0F), fc(3.0F, 0.0F),
            fc(4.0F, 2.0F), fc(8.0F, 0.0F), fc(7.0F, 0.0F),
            fc(2.0F, 0.0F), fc(1.0F, 3.0F), fc(6.0F, 0.0F), fc(4.0F, -1.0F),
            fc(2.0F, 2.0F), fc(5.0F, 0.0F), fc(4.0F, 0.0F)
        };
        const float _Complex x_buf[] = {
            fc(5.0F, 0.0F), fc(7.0F, 0.0F), fc(77.0F, 0.0F),
            fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(66.0F, 0.0F)
        };
        float _Complex b_buf[14] = {0.0F};
        const float _Complex expected_b[] = {
            fc(5.0F, 5.0F), fc(10.0F, -5.0F), 0.0F, fc(21.0F, 0.0F),
            fc(28.0F, 14.0F), 0.0F, 0.0F,
            fc(4.0F, 0.0F), fc(2.0F, 6.0F), 0.0F, fc(12.0F, -3.0F),
            fc(6.0F, 6.0F), 0.0F, 0.0F
        };

        cblas_cdgmm_batch_strided('R', 2, 2, a_buf, 3, 7, x_buf, 1, 3,
                                  b_buf, 3, 7, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b_buf, expected_b, 14, 1.0E-6F),
                    "cblas_cdgmm_batch_strided right batches");
    }

    TEST_CASE("special IEEE values survive zero-batch quick returns");
    {
        const float _Complex a_buf[] = {fc((float)NAN, 0.0F), fc(1.0F, 0.0F),
                                        fc((float)INFINITY, 0.0F), fc(2.0F, 0.0F)};
        const float _Complex x_buf[] = {fc(1.0F, 0.0F), fc(3.0F, 0.0F),
                                        fc(2.0F, 0.0F), fc(4.0F, 0.0F)};
        float _Complex b_buf[] = {fc((float)NAN, 1.0F), fc(-7.0F, 0.0F),
                                  fc((float)INFINITY, (float)-INFINITY), fc(-8.0F, 0.0F)};
        const float _Complex expected_b[] = {fc((float)NAN, 1.0F), fc(-7.0F, 0.0F),
                                             fc((float)INFINITY, (float)-INFINITY), fc(-8.0F, 0.0F)};

        cblas_cdgmm_batch_strided('L', 1, 1, a_buf, 1, 2, x_buf, 1, 2, b_buf, 1, 2, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(b_buf, expected_b, 4, 0.0F),
                    "cblas_cdgmm_batch_strided IEEE zero batch");
    }

    TEST_CASE("invalid side quick return leaves output unchanged");
    {
        const float _Complex a_buf[] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F),
                                        fc(3.0F, 0.0F), fc(4.0F, 0.0F)};
        const float _Complex x_buf[] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F),
                                        fc(3.0F, 0.0F), fc(4.0F, 0.0F)};
        float _Complex b_buf[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F),
                                  fc((float)INFINITY, -1.0F), fc(5.0F, -3.0F)};
        const float _Complex expected_b[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F),
                                             fc((float)INFINITY, -1.0F), fc(5.0F, -3.0F)};

        cblas_cdgmm_batch_strided('Q', 1, 1, a_buf, 1, 2, x_buf, 1, 2, b_buf, 1, 2, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(b_buf, expected_b, 4, 0.0F),
                    "cblas_cdgmm_batch_strided invalid side");
    }

    TEST_CASE("batch_count zero quick return with NULL inputs leaves output unchanged");
    {
        float _Complex b_buf[] = {fc((float)NAN, 1.0F), fc(-7.0F, 0.0F),
                                  fc((float)INFINITY, -2.0F), fc(-8.0F, 0.0F)};
        const float _Complex expected_b[] = {fc((float)NAN, 1.0F), fc(-7.0F, 0.0F),
                                             fc((float)INFINITY, -2.0F), fc(-8.0F, 0.0F)};

        cblas_cdgmm_batch_strided('L', 2, 2, NULL, 2, 7, NULL, 1, 3, b_buf, 2, 7, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(b_buf, expected_b, 4, 0.0F),
                    "cblas_cdgmm_batch_strided zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_cdgmm_batch_strided_basic();
    print_test_summary("cblas_cdgmm_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}