/* Focused tests for zla_gbamv_ */
#include "../test_common.h"

extern void zla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double _Complex *ab, int *ldab,
                       double _Complex *x, int *incx, double *beta, double *y, int *incy);

enum {
    FB_ILATRANS_NO_TRANS = 111,
    FB_ILATRANS_CONJ_TRANS = 113,
};

static void test_zla_gbamv_basic(void) {
    TEST_SUITE("zla_gbamv_ basic");

    TEST_CASE("No-trans uses complex 1-norm absolute values");
    {
        int trans = FB_ILATRANS_NO_TRANS;
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 0;
        int ldab = 2;
        int incx = 1;
        int incy = 1;
        double alpha = 1.0;
        double beta = 0.5;
        double _Complex ab[4] = {1.0 + 2.0 * _Complex_I, -3.0 + 4.0 * _Complex_I, -5.0 + 6.0 * _Complex_I,
                                 0.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {3.0 - 4.0 * _Complex_I, -1.0 + 2.0 * _Complex_I};
        double y[2] = {-2.0, 0.5};

        zla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 22.0, 1.0e-12, "zla_gbamv no-trans row0");
        ASSERT_EQ_DBL(y[1], 82.25, 1.0e-12, "zla_gbamv no-trans row1");
    }

    TEST_CASE("Conjugate-transpose uses transpose band traversal");
    {
        int trans = FB_ILATRANS_CONJ_TRANS;
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 0;
        int ldab = 2;
        int incx = 1;
        int incy = -1;
        double alpha = 1.0;
        double beta = 0.5;
        double _Complex ab[4] = {1.0 + 2.0 * _Complex_I, -3.0 + 4.0 * _Complex_I, -5.0 + 6.0 * _Complex_I,
                                 0.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {1.0 - 1.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double y[2] = {1.0, -2.0};

        zla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 22.5, 1.0e-12, "zla_gbamv conj-trans stored y0");
        ASSERT_EQ_DBL(y[1], 15.0, 1.0e-12, "zla_gbamv conj-trans stored y1");
    }

    TEST_CASE("Signed SAFE1 follows beta-scaled sign");
    {
        int trans = FB_ILATRANS_NO_TRANS;
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        int incx = 1;
        int incy = 1;
        double alpha = 0.0;
        double beta = -2.0;
        double _Complex ab[1] = {0.0 + 0.0 * _Complex_I};
        double _Complex x[1] = {0.0 + 0.0 * _Complex_I};
        double y[1] = {DBL_MIN};

        zla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], -4.0 * DBL_MIN, 0.0, "zla_gbamv safe1 sign");
    }

    TEST_CASE("Quick return leaves y unchanged");
    {
        int trans = FB_ILATRANS_NO_TRANS;
        int m = 1;
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        int incx = 1;
        int incy = 1;
        double alpha = 0.0;
        double beta = 1.0;
        double _Complex ab[1] = {5.0 + 6.0 * _Complex_I};
        double _Complex x[1] = {-3.0 + 2.0 * _Complex_I};
        double y[1] = {-7.0};

        zla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], -7.0, 0.0, "zla_gbamv quick return");
    }
}

int main(void) {
    srand(42);
    test_zla_gbamv_basic();
    print_test_summary("zla_gbamv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
