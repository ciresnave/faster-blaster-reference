/* Deterministic tests for zgbmvx_ */
#include "../test_common.h"

extern void zgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, double _Complex *alpha, double _Complex *ab,
                    int *ldab, double _Complex *x, int *incx, double _Complex *beta, double _Complex *y, int *incy);

static void test_zgbmvx_basic(void) {
    TEST_SUITE("zgbmvx_ basic");
    TEST_CASE("No-trans handles negative output stride");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = -1;
        double _Complex alpha = (1.0 + (0.0 * _Complex_I));
        double _Complex beta = (0.0 + (0.0 * _Complex_I));
        double _Complex ab[6] = {(0.0 + (0.0 * _Complex_I)), (1.0 + (1.0 * _Complex_I)), (3.0 + (0.0 * _Complex_I)),
                                 (2.0 - (1.0 * _Complex_I)), (4.0 + (2.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        double _Complex x[2] = {(1.0 + (1.0 * _Complex_I)), (2.0 - (1.0 * _Complex_I))};
        double _Complex y[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};

        zgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(creal(y[0]), 13.0, 1.0e-12, "zgbmvx stored y0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 3.0, 1.0e-12, "zgbmvx stored y0 imag");
        ASSERT_EQ_DBL(creal(y[1]), 3.0, 1.0e-12, "zgbmvx stored y1 real");
        ASSERT_EQ_DBL(cimag(y[1]), -2.0, 1.0e-12, "zgbmvx stored y1 imag");
    }
    TEST_CASE("Conjugate-transpose conjugates band entries");
    {
        char trans = 'C';
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = (1.0 + (0.0 * _Complex_I));
        double _Complex beta = (0.0 + (0.0 * _Complex_I));
        double _Complex ab[6] = {(0.0 + (0.0 * _Complex_I)), (1.0 + (1.0 * _Complex_I)), (3.0 + (0.0 * _Complex_I)),
                                 (2.0 - (1.0 * _Complex_I)), (4.0 + (2.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        double _Complex x[2] = {(1.0 + (1.0 * _Complex_I)), (2.0 - (1.0 * _Complex_I))};
        double _Complex y[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};

        zgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(creal(y[0]), 8.0, 1.0e-12, "zgbmvx conj y0 real");
        ASSERT_EQ_DBL(cimag(y[0]), -3.0, 1.0e-12, "zgbmvx conj y0 imag");
        ASSERT_EQ_DBL(creal(y[1]), 7.0, 1.0e-12, "zgbmvx conj y1 real");
        ASSERT_EQ_DBL(cimag(y[1]), -5.0, 1.0e-12, "zgbmvx conj y1 imag");
    }
    TEST_CASE("Quick return leaves y unchanged when alpha is zero and beta is one");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        int incx = 1;
        int incy = 1;
        double _Complex alpha = (0.0 + (0.0 * _Complex_I));
        double _Complex beta = (1.0 + (0.0 * _Complex_I));
        double _Complex ab[2] = {(4.0 + (0.0 * _Complex_I)), (5.0 + (0.0 * _Complex_I))};
        double _Complex x[2] = {(7.0 + (0.0 * _Complex_I)), (8.0 + (0.0 * _Complex_I))};
        double _Complex y[2] = {(-3.0 + (2.0 * _Complex_I)), (9.0 - (1.0 * _Complex_I))};

        zgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(creal(y[0]), -3.0, 1.0e-12, "zgbmvx quick return y0 real");
        ASSERT_EQ_DBL(cimag(y[0]), 2.0, 1.0e-12, "zgbmvx quick return y0 imag");
        ASSERT_EQ_DBL(creal(y[1]), 9.0, 1.0e-12, "zgbmvx quick return y1 real");
        ASSERT_EQ_DBL(cimag(y[1]), -1.0, 1.0e-12, "zgbmvx quick return y1 imag");
    }
}

int main(void) {
    srand(42);
    test_zgbmvx_basic();
    print_test_summary("zgbmvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
