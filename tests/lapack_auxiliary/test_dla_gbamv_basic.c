/* Focused tests for dla_gbamv_ */
#include "../test_common.h"

extern void dla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab, double *x,
                       int *incx, double *beta, double *y, int *incy);

enum {
    FB_ILATRANS_NO_TRANS = 111,
    FB_ILATRANS_TRANS = 112,
};

static void test_dla_gbamv_basic(void) {
    TEST_SUITE("dla_gbamv_ basic");

    TEST_CASE("No-trans uses band storage and absolute values");
    {
        int trans = FB_ILATRANS_NO_TRANS;
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        double alpha = 2.0;
        double beta = 0.0;
        double ab[9] = {0.0, -1.0, 2.0, -3.0, 4.0, -5.0, 6.0, -7.0, 0.0};
        double x[3] = {-1.0, 2.0, -3.0};
        double y[3] = {9.0, -9.0, 1.0};

        dla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 14.0, 1.0e-12, "dla_gbamv no-trans row0");
        ASSERT_EQ_DBL(y[1], 56.0, 1.0e-12, "dla_gbamv no-trans row1");
        ASSERT_EQ_DBL(y[2], 62.0, 1.0e-12, "dla_gbamv no-trans row2");
    }

    TEST_CASE("Transpose handles negative output stride");
    {
        int trans = FB_ILATRANS_TRANS;
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = -1;
        int incy = -1;
        double alpha = 1.0;
        double beta = 0.5;
        double ab[9] = {0.0, -1.0, 2.0, -3.0, 4.0, -5.0, 6.0, -7.0, 0.0};
        double x[3] = {4.0, -2.0, 1.0};
        double y[3] = {30.0, -20.0, 10.0};

        dla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], 55.0, 1.0e-12, "dla_gbamv transpose stored y0");
        ASSERT_EQ_DBL(y[1], 41.0, 1.0e-12, "dla_gbamv transpose stored y1");
        ASSERT_EQ_DBL(y[2], 10.0, 1.0e-12, "dla_gbamv transpose stored y2");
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
        double ab[1] = {0.0};
        double x[1] = {0.0};
        double y[1] = {DBL_MIN};

        dla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], -4.0 * DBL_MIN, 0.0, "dla_gbamv safe1 sign");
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
        double ab[1] = {5.0};
        double x[1] = {-3.0};
        double y[1] = {-7.0};

        dla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_DBL(y[0], -7.0, 0.0, "dla_gbamv quick return");
    }
}

int main(void) {
    srand(42);
    test_dla_gbamv_basic();
    print_test_summary("dla_gbamv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
