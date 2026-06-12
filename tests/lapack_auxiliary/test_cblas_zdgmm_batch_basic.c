#include "../test_common.h"

static double _Complex zc(double re, double im) {
    return re + (im * _Complex_I);
}

extern void cblas_zdgmm_batch(char side, int m, int n, const double _Complex *a, int lda, const double _Complex *x,
                              int incx, double _Complex *b, int ldb, int batch_count);

static void test_cblas_zdgmm_batch_basic(void) {
    TEST_SUITE("cblas_zdgmm_batch basic");

    TEST_CASE("left batch offset with incx = -1 preserves guards");
    {
        const double _Complex a_buf[] = {
            zc(11.0, 1.0), zc(1.0, 1.0),  zc(2.0, -1.0), zc(9.0, 0.0),
            zc(3.0, 2.0),  zc(4.0, 0.0),  zc(8.0, 0.0),  zc(1.0, -2.0),
            zc(2.0, 3.0),  zc(7.0, 0.0),  zc(3.0, -1.0), zc(4.0, 1.0),
            zc(6.0, 0.0),  zc(22.0, -1.0)};
        const double _Complex x_buf[] = {
            zc(77.0, 0.0), zc(3.0, 0.0), zc(2.0, 0.0),
            zc(5.0, 0.0),  zc(4.0, 0.0), zc(66.0, 0.0)};
        double _Complex b_buf[] = {
            zc(-1.0, 0.0),  zc(-10.0, 1.0), zc(-20.0, 1.0), zc(-30.0, 1.0),
            zc(-40.0, 1.0), zc(-50.0, 1.0), zc(-60.0, 1.0), zc(-70.0, 1.0),
            zc(-80.0, 1.0), zc(-90.0, 1.0), zc(-100.0, 1.0), zc(-110.0, 1.0),
            zc(-120.0, 1.0), zc(-2.0, 0.0)};
        const double _Complex expected_a[] = {
            zc(11.0, 1.0), zc(1.0, 1.0),  zc(2.0, -1.0), zc(9.0, 0.0),
            zc(3.0, 2.0),  zc(4.0, 0.0),  zc(8.0, 0.0),  zc(1.0, -2.0),
            zc(2.0, 3.0),  zc(7.0, 0.0),  zc(3.0, -1.0), zc(4.0, 1.0),
            zc(6.0, 0.0),  zc(22.0, -1.0)};
        const double _Complex expected_x[] = {
            zc(77.0, 0.0), zc(3.0, 0.0), zc(2.0, 0.0),
            zc(5.0, 0.0),  zc(4.0, 0.0), zc(66.0, 0.0)};
        const double _Complex expected_b[] = {
            zc(-1.0, 0.0),  zc(2.0, 2.0),   zc(6.0, -3.0),  zc(-30.0, 1.0),
            zc(6.0, 4.0),   zc(12.0, 0.0),  zc(-60.0, 1.0), zc(4.0, -8.0),
            zc(10.0, 15.0), zc(-90.0, 1.0), zc(12.0, -4.0), zc(20.0, 5.0),
            zc(-120.0, 1.0), zc(-2.0, 0.0)};

        cblas_zdgmm_batch('L', 2, 2, a_buf + 1, 3, x_buf + 1, -1, b_buf + 1, 3, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a_buf, expected_a, 14, 0.0), "cblas_zdgmm_batch subset A unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(x_buf, expected_x, 6, 0.0), "cblas_zdgmm_batch offset X unchanged");
        ASSERT_TRUE(compare_complex_double_array_ieee(b_buf, expected_b, 14, 1.0E-12), "cblas_zdgmm_batch offset output");
    }

    TEST_CASE("right batch updates every matrix");
    {
        const double _Complex a[] = {
            zc(1.0, 1.0), zc(2.0, -1.0), zc(3.0, 0.0), zc(4.0, 2.0),
            zc(2.0, 0.0), zc(1.0, 3.0),  zc(4.0, -1.0), zc(2.0, 2.0)};
        const double _Complex x[] = {zc(5.0, 0.0), zc(7.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0)};
        double _Complex b[8] = {0.0};
        const double _Complex expected[] = {
            zc(5.0, 5.0), zc(10.0, -5.0), zc(21.0, 0.0), zc(28.0, 14.0),
            zc(4.0, 0.0), zc(2.0, 6.0),   zc(12.0, -3.0), zc(6.0, 6.0)};

        cblas_zdgmm_batch('R', 2, 2, a, 2, x, 1, b, 2, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 8, 1.0E-12), "cblas_zdgmm_batch right batches");
    }

    TEST_CASE("special IEEE values survive zero-batch quick returns");
    {
        const double _Complex a[] = {zc(NAN, 0.0), zc(INFINITY, 0.0)};
        const double _Complex x[] = {zc(1.0, 0.0), zc(2.0, 0.0)};
        double _Complex b[] = {zc(NAN, 1.0), zc(INFINITY, -INFINITY)};
        const double _Complex expected[] = {zc(NAN, 1.0), zc(INFINITY, -INFINITY)};

        cblas_zdgmm_batch('L', 1, 1, a, 1, x, 1, b, 1, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 2, 0.0), "cblas_zdgmm_batch IEEE zero batch");
    }

    TEST_CASE("invalid side quick return leaves output unchanged");
    {
        const double _Complex a[] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0)};
        const double _Complex x[] = {zc(1.0, 0.0), zc(2.0, 0.0)};
        double _Complex b[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -1.0), zc(5.0, -3.0)};
        const double _Complex expected[] = {zc(NAN, 1.0), zc(-0.0, 2.0), zc(INFINITY, -1.0), zc(5.0, -3.0)};

        cblas_zdgmm_batch('Q', 2, 1, a, 2, x, 1, b, 2, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 4, 0.0), "cblas_zdgmm_batch invalid side");
    }

    TEST_CASE("batch_count zero quick return with NULL inputs leaves output unchanged");
    {
        double _Complex b[] = {zc(NAN, 1.0), zc(INFINITY, -2.0)};
        const double _Complex expected[] = {zc(NAN, 1.0), zc(INFINITY, -2.0)};

        cblas_zdgmm_batch('L', 2, 2, NULL, 2, NULL, 1, b, 2, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 2, 0.0), "cblas_zdgmm_batch zero batch");
    }
}

int main(void) {
    srand(42);
    test_cblas_zdgmm_batch_basic();
    print_test_summary("cblas_zdgmm_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}