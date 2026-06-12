#include "../test_common.h"

static float _Complex fc(float re, float im) {
    return re + (im * _Complex_I);
}

extern void cblas_cgemv_batch(char trans, int m, int n, float _Complex alpha,
                              const float _Complex **a, int lda, const float _Complex **x, int incx,
                              float _Complex beta, float _Complex **y, int incy, int batch_count);

static void test_cblas_cgemv_batch_basic(void) {
    TEST_SUITE("cblas_cgemv_batch basic");

    TEST_CASE("unit stride complex updates every batch");
    {
        const float _Complex a0[] = {fc(1.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, 0.0F)};
        const float _Complex a1[] = {fc(2.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(-1.0F, 0.0F)};
        const float _Complex x0[] = {fc(1.0F, 2.0F), fc(-1.0F, 0.5F)};
        const float _Complex x1[] = {fc(0.5F, -0.5F), fc(2.0F, 1.0F)};
        float _Complex y0[] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
        float _Complex y1[] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
        const float _Complex *ap[] = {a0, a1};
        const float _Complex *xp[] = {x0, x1};
        float _Complex *yp[] = {y0, y1};

        cblas_cgemv_batch('N', 2, 2, fc(1.0F, 0.0F), ap, 2, xp, 1, fc(0.0F, 0.0F), yp, 1, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y0[0], fc(1.0F, 2.0F), 1.0E-6F), "cblas_cgemv_batch unit stride batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y0[1], fc(-1.0F, 0.5F), 1.0E-6F), "cblas_cgemv_batch unit stride batch0 y1");
        ASSERT_TRUE(ieee_equal_complex_float(y1[0], fc(1.0F, -1.0F), 1.0E-6F), "cblas_cgemv_batch unit stride batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y1[1], fc(-2.0F, -1.0F), 1.0E-6F), "cblas_cgemv_batch unit stride batch1 y1");
    }

    TEST_CASE("embedded subset updates respect per-batch strides");
    {
        const float _Complex a0[] = {fc(1.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, 0.0F)};
        const float _Complex a1[] = {fc(2.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.5F, 0.0F)};
        const float _Complex x0[] = {fc(1.0F, 1.0F), fc(9.0F, 9.0F), fc(-2.0F, 0.5F), fc(8.0F, 8.0F)};
        const float _Complex x1[] = {fc(0.5F, -1.0F), fc(7.0F, 7.0F), fc(-3.0F, 2.0F), fc(6.0F, 6.0F)};
        float _Complex y0[] = {fc(4.0F, -1.0F), fc(5.0F, 5.0F), fc(-1.0F, 2.0F), fc(6.0F, 6.0F)};
        float _Complex y1[] = {fc(2.0F, 3.0F), fc(7.0F, 7.0F), fc(6.0F, -1.0F), fc(8.0F, 8.0F)};
        const float _Complex *ap[] = {a0, a1};
        const float _Complex *xp[] = {x0, x1};
        float _Complex *yp[] = {y0, y1};

        cblas_cgemv_batch('N', 2, 2, fc(1.0F, 0.0F), ap, 2, xp, 2, fc(1.0F, 0.0F), yp, 2, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y0[0], fc(5.0F, 0.0F), 1.0E-6F), "cblas_cgemv_batch subset batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y0[1], fc(5.0F, 5.0F), 1.0E-6F), "cblas_cgemv_batch subset batch0 guard1");
        ASSERT_TRUE(ieee_equal_complex_float(y0[2], fc(-3.0F, 2.5F), 1.0E-6F), "cblas_cgemv_batch subset batch0 y2");
        ASSERT_TRUE(ieee_equal_complex_float(y0[3], fc(6.0F, 6.0F), 1.0E-6F), "cblas_cgemv_batch subset batch0 guard3");
        ASSERT_TRUE(ieee_equal_complex_float(y1[0], fc(3.0F, 1.0F), 1.0E-6F), "cblas_cgemv_batch subset batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y1[1], fc(7.0F, 7.0F), 1.0E-6F), "cblas_cgemv_batch subset batch1 guard1");
        ASSERT_TRUE(ieee_equal_complex_float(y1[2], fc(4.5F, 0.0F), 1.0E-6F), "cblas_cgemv_batch subset batch1 y2");
        ASSERT_TRUE(ieee_equal_complex_float(y1[3], fc(8.0F, 8.0F), 1.0E-6F), "cblas_cgemv_batch subset batch1 guard3");
    }

    TEST_CASE("special IEEE values preserve non-finite lanes");
    {
        const float _Complex a0[] = {fc(1.0F, 0.0F)};
        const float _Complex a1[] = {fc(1.0F, 0.0F)};
        const float _Complex x0[] = {fc((float)INFINITY, 1.0F)};
        const float _Complex x1[] = {fc((float)NAN, (float)-INFINITY)};
        float _Complex y0[] = {fc(0.0F, 0.0F)};
        float _Complex y1[] = {fc(0.0F, 0.0F)};
        const float _Complex *ap[] = {a0, a1};
        const float _Complex *xp[] = {x0, x1};
        float _Complex *yp[] = {y0, y1};

        cblas_cgemv_batch('N', 1, 1, fc(1.0F, 0.0F), ap, 1, xp, 1, fc(0.0F, 0.0F), yp, 1, 2);
        ASSERT_TRUE(!isfinite(crealf(y0[0])) || !isfinite(cimagf(y0[0])), "cblas_cgemv_batch IEEE batch0");
        ASSERT_TRUE(!isfinite(crealf(y1[0])) || !isfinite(cimagf(y1[0])), "cblas_cgemv_batch IEEE batch1");
    }

    TEST_CASE("alpha zero scales outputs without input batches");
    {
        float _Complex y0[] = {fc(5.0F, -1.0F), fc(-6.0F, 2.0F)};
        float _Complex y1[] = {fc(1.5F, 0.5F), fc(2.0F, -0.25F)};
        float _Complex *yp[] = {y0, y1};

        cblas_cgemv_batch('N', 2, 2, fc(0.0F, 0.0F), NULL, 2, NULL, 1, fc(-2.0F, 0.0F), yp, 1, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y0[0], fc(-10.0F, 2.0F), 1.0E-6F), "cblas_cgemv_batch alpha zero batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y0[1], fc(12.0F, -4.0F), 1.0E-6F), "cblas_cgemv_batch alpha zero batch0 y1");
        ASSERT_TRUE(ieee_equal_complex_float(y1[0], fc(-3.0F, -1.0F), 1.0E-6F), "cblas_cgemv_batch alpha zero batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y1[1], fc(-4.0F, 0.5F), 1.0E-6F), "cblas_cgemv_batch alpha zero batch1 y1");
    }

    TEST_CASE("m = 0 quick return leaves all batches unchanged");
    {
        int m = 0;
        const float _Complex a0[] = {fc(1.0F, 0.0F)};
        const float _Complex a1[] = {fc(1.0F, 0.0F)};
        const float _Complex x0[] = {fc(1.0F, 0.0F)};
        const float _Complex x1[] = {fc(-1.0F, 1.0F)};
        float _Complex y0[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F)};
        float _Complex y1[] = {fc((float)INFINITY, (float)-INFINITY), fc(3.0F, 4.0F)};
        const float _Complex expected0[] = {fc((float)NAN, 1.0F), fc(-0.0F, 2.0F)};
        const float _Complex expected1[] = {fc((float)INFINITY, (float)-INFINITY), fc(3.0F, 4.0F)};
        const float _Complex *ap[] = {a0, a1};
        const float _Complex *xp[] = {x0, x1};
        float _Complex *yp[] = {y0, y1};

        cblas_cgemv_batch('N', m, 1, fc(1.0F, 0.0F), ap, 1, xp, 1, fc(1.0F, 0.0F), yp, 1, 2);
        ASSERT_TRUE(ieee_equal_complex_float(y0[0], expected0[0], 0.0F), "cblas_cgemv_batch quick return batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y0[1], expected0[1], 0.0F), "cblas_cgemv_batch quick return batch0 y1");
        ASSERT_TRUE(ieee_equal_complex_float(y1[0], expected1[0], 0.0F), "cblas_cgemv_batch quick return batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_float(y1[1], expected1[1], 0.0F), "cblas_cgemv_batch quick return batch1 y1");
    }
}

int main(void) {
    srand(42);
    test_cblas_cgemv_batch_basic();
    print_test_summary("cblas_cgemv_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
