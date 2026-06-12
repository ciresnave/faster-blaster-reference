#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_zgemv_batch(char trans, int m, int n, double _Complex alpha,
                              const double _Complex **a, int lda, const double _Complex **x, int incx,
                              double _Complex beta, double _Complex **y, int incy, int batch_count);

static void test_cblas_zgemv_batch_basic(void) {
    TEST_SUITE("cblas_zgemv_batch basic");

    TEST_CASE("unit stride complex updates every batch");
    {
        const double _Complex a0[] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
        const double _Complex a1[] = {zc(2.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(-1.0, 0.0)};
        const double _Complex x0[] = {zc(1.0, 2.0), zc(-1.0, 0.5)};
        const double _Complex x1[] = {zc(0.5, -0.5), zc(2.0, 1.0)};
        double _Complex y0[] = {zc(0.0, 0.0), zc(0.0, 0.0)};
        double _Complex y1[] = {zc(0.0, 0.0), zc(0.0, 0.0)};
        const double _Complex *ap[] = {a0, a1};
        const double _Complex *xp[] = {x0, x1};
        double _Complex *yp[] = {y0, y1};

        cblas_zgemv_batch('N', 2, 2, zc(1.0, 0.0), ap, 2, xp, 1, zc(0.0, 0.0), yp, 1, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y0[0], zc(1.0, 2.0), 1.0E-12), "cblas_zgemv_batch unit stride batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y0[1], zc(-1.0, 0.5), 1.0E-12), "cblas_zgemv_batch unit stride batch0 y1");
        ASSERT_TRUE(ieee_equal_complex_double(y1[0], zc(1.0, -1.0), 1.0E-12), "cblas_zgemv_batch unit stride batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y1[1], zc(-2.0, -1.0), 1.0E-12), "cblas_zgemv_batch unit stride batch1 y1");
    }

    TEST_CASE("embedded subset updates respect per-batch strides");
    {
        const double _Complex a0[] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
        const double _Complex a1[] = {zc(2.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.5, 0.0)};
        const double _Complex x0[] = {zc(1.0, 1.0), zc(9.0, 9.0), zc(-2.0, 0.5), zc(8.0, 8.0)};
        const double _Complex x1[] = {zc(0.5, -1.0), zc(7.0, 7.0), zc(-3.0, 2.0), zc(6.0, 6.0)};
        double _Complex y0[] = {zc(4.0, -1.0), zc(5.0, 5.0), zc(-1.0, 2.0), zc(6.0, 6.0)};
        double _Complex y1[] = {zc(2.0, 3.0), zc(7.0, 7.0), zc(6.0, -1.0), zc(8.0, 8.0)};
        const double _Complex *ap[] = {a0, a1};
        const double _Complex *xp[] = {x0, x1};
        double _Complex *yp[] = {y0, y1};

        cblas_zgemv_batch('N', 2, 2, zc(1.0, 0.0), ap, 2, xp, 2, zc(1.0, 0.0), yp, 2, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y0[0], zc(5.0, 0.0), 1.0E-12), "cblas_zgemv_batch subset batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y0[1], zc(5.0, 5.0), 1.0E-12), "cblas_zgemv_batch subset batch0 guard1");
        ASSERT_TRUE(ieee_equal_complex_double(y0[2], zc(-3.0, 2.5), 1.0E-12), "cblas_zgemv_batch subset batch0 y2");
        ASSERT_TRUE(ieee_equal_complex_double(y0[3], zc(6.0, 6.0), 1.0E-12), "cblas_zgemv_batch subset batch0 guard3");
        ASSERT_TRUE(ieee_equal_complex_double(y1[0], zc(3.0, 1.0), 1.0E-12), "cblas_zgemv_batch subset batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y1[1], zc(7.0, 7.0), 1.0E-12), "cblas_zgemv_batch subset batch1 guard1");
        ASSERT_TRUE(ieee_equal_complex_double(y1[2], zc(4.5, 0.0), 1.0E-12), "cblas_zgemv_batch subset batch1 y2");
        ASSERT_TRUE(ieee_equal_complex_double(y1[3], zc(8.0, 8.0), 1.0E-12), "cblas_zgemv_batch subset batch1 guard3");
    }

    TEST_CASE("special IEEE values preserve non-finite lanes");
    {
        const double _Complex a0[] = {zc(1.0, 0.0)};
        const double _Complex a1[] = {zc(1.0, 0.0)};
        const double _Complex x0[] = {zc((double)INFINITY, 1.0)};
        const double _Complex x1[] = {zc((double)NAN, (double)-INFINITY)};
        double _Complex y0[] = {zc(0.0, 0.0)};
        double _Complex y1[] = {zc(0.0, 0.0)};
        const double _Complex *ap[] = {a0, a1};
        const double _Complex *xp[] = {x0, x1};
        double _Complex *yp[] = {y0, y1};

        cblas_zgemv_batch('N', 1, 1, zc(1.0, 0.0), ap, 1, xp, 1, zc(0.0, 0.0), yp, 1, 2);
        ASSERT_TRUE(!isfinite(creal(y0[0])) || !isfinite(cimag(y0[0])), "cblas_zgemv_batch IEEE batch0");
        ASSERT_TRUE(!isfinite(creal(y1[0])) || !isfinite(cimag(y1[0])), "cblas_zgemv_batch IEEE batch1");
    }

    TEST_CASE("alpha zero scales outputs without input batches");
    {
        double _Complex y0[] = {zc(5.0, -1.0), zc(-6.0, 2.0)};
        double _Complex y1[] = {zc(1.5, 0.5), zc(2.0, -0.25)};
        double _Complex *yp[] = {y0, y1};

        cblas_zgemv_batch('N', 2, 2, zc(0.0, 0.0), NULL, 2, NULL, 1, zc(-2.0, 0.0), yp, 1, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y0[0], zc(-10.0, 2.0), 1.0E-12), "cblas_zgemv_batch alpha zero batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y0[1], zc(12.0, -4.0), 1.0E-12), "cblas_zgemv_batch alpha zero batch0 y1");
        ASSERT_TRUE(ieee_equal_complex_double(y1[0], zc(-3.0, -1.0), 1.0E-12), "cblas_zgemv_batch alpha zero batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y1[1], zc(-4.0, 0.5), 1.0E-12), "cblas_zgemv_batch alpha zero batch1 y1");
    }

    TEST_CASE("m = 0 quick return leaves all batches unchanged");
    {
        int m = 0;
        const double _Complex a0[] = {zc(1.0, 0.0)};
        const double _Complex a1[] = {zc(1.0, 0.0)};
        const double _Complex x0[] = {zc(1.0, 0.0)};
        const double _Complex x1[] = {zc(-1.0, 1.0)};
        double _Complex y0[] = {zc((double)NAN, 1.0), zc(-0.0, 2.0)};
        double _Complex y1[] = {zc((double)INFINITY, (double)-INFINITY), zc(3.0, 4.0)};
        const double _Complex expected0[] = {zc((double)NAN, 1.0), zc(-0.0, 2.0)};
        const double _Complex expected1[] = {zc((double)INFINITY, (double)-INFINITY), zc(3.0, 4.0)};
        const double _Complex *ap[] = {a0, a1};
        const double _Complex *xp[] = {x0, x1};
        double _Complex *yp[] = {y0, y1};

        cblas_zgemv_batch('N', m, 1, zc(1.0, 0.0), ap, 1, xp, 1, zc(1.0, 0.0), yp, 1, 2);
        ASSERT_TRUE(ieee_equal_complex_double(y0[0], expected0[0], 0.0), "cblas_zgemv_batch quick return batch0 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y0[1], expected0[1], 0.0), "cblas_zgemv_batch quick return batch0 y1");
        ASSERT_TRUE(ieee_equal_complex_double(y1[0], expected1[0], 0.0), "cblas_zgemv_batch quick return batch1 y0");
        ASSERT_TRUE(ieee_equal_complex_double(y1[1], expected1[1], 0.0), "cblas_zgemv_batch quick return batch1 y1");
    }
}

int main(void) {
    srand(42);
    test_cblas_zgemv_batch_basic();
    print_test_summary("cblas_zgemv_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
