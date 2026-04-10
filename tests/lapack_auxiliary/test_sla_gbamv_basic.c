/* Focused tests for sla_gbamv_ */
#include "../test_common.h"

extern void sla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x,
                       int *incx, float *beta, float *y, int *incy);

enum {
    FB_ILATRANS_NO_TRANS = 111,
    FB_ILATRANS_TRANS = 112,
};

static void test_sla_gbamv_basic(void) {
    TEST_SUITE("sla_gbamv_ basic");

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
        float alpha = 2.0F;
        float beta = 0.0F;
        float ab[9] = {0.0F, -1.0F, 2.0F, -3.0F, 4.0F, -5.0F, 6.0F, -7.0F, 0.0F};
        float x[3] = {-1.0F, 2.0F, -3.0F};
        float y[3] = {9.0F, -9.0F, 1.0F};

        sla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], 14.0F, 1.0e-6F, "sla_gbamv no-trans row0");
        ASSERT_EQ_FLT(y[1], 56.0F, 1.0e-6F, "sla_gbamv no-trans row1");
        ASSERT_EQ_FLT(y[2], 62.0F, 1.0e-6F, "sla_gbamv no-trans row2");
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
        float alpha = 1.0F;
        float beta = 0.5F;
        float ab[9] = {0.0F, -1.0F, 2.0F, -3.0F, 4.0F, -5.0F, 6.0F, -7.0F, 0.0F};
        float x[3] = {4.0F, -2.0F, 1.0F};
        float y[3] = {30.0F, -20.0F, 10.0F};

        sla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], 55.0F, 1.0e-6F, "sla_gbamv transpose stored y0");
        ASSERT_EQ_FLT(y[1], 41.0F, 1.0e-6F, "sla_gbamv transpose stored y1");
        ASSERT_EQ_FLT(y[2], 10.0F, 1.0e-6F, "sla_gbamv transpose stored y2");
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
        float alpha = 0.0F;
        float beta = -2.0F;
        float ab[1] = {0.0F};
        float x[1] = {0.0F};
        float y[1] = {FLT_MIN};

        sla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], -4.0F * FLT_MIN, 0.0F, "sla_gbamv safe1 sign");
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
        float alpha = 0.0F;
        float beta = 1.0F;
        float ab[1] = {5.0F};
        float x[1] = {-3.0F};
        float y[1] = {-7.0F};

        sla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], -7.0F, 0.0F, "sla_gbamv quick return");
    }
}

int main(void) {
    srand(42);
    test_sla_gbamv_basic();
    print_test_summary("sla_gbamv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
