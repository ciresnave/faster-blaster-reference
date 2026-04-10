/* Focused tests for cla_gbamv_ */
#include "../test_common.h"

extern void cla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float _Complex *ab, int *ldab,
                       float _Complex *x, int *incx, float *beta, float *y, int *incy);

enum {
    FB_ILATRANS_NO_TRANS = 111,
    FB_ILATRANS_CONJ_TRANS = 113,
};

static void test_cla_gbamv_basic(void) {
    TEST_SUITE("cla_gbamv_ basic");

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
        float alpha = 1.0F;
        float beta = 0.5F;
        float _Complex ab[4] = {1.0F + 2.0F * _Complex_I, -3.0F + 4.0F * _Complex_I, -5.0F + 6.0F * _Complex_I,
                                0.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {3.0F - 4.0F * _Complex_I, -1.0F + 2.0F * _Complex_I};
        float y[2] = {-2.0F, 0.5F};

        cla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], 22.0F, 1.0e-5F, "cla_gbamv no-trans row0");
        ASSERT_EQ_FLT(y[1], 82.25F, 1.0e-5F, "cla_gbamv no-trans row1");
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
        float alpha = 1.0F;
        float beta = 0.5F;
        float _Complex ab[4] = {1.0F + 2.0F * _Complex_I, -3.0F + 4.0F * _Complex_I, -5.0F + 6.0F * _Complex_I,
                                0.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {1.0F - 1.0F * _Complex_I, 2.0F + 0.0F * _Complex_I};
        float y[2] = {1.0F, -2.0F};

        cla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], 22.5F, 1.0e-5F, "cla_gbamv conj-trans stored y0");
        ASSERT_EQ_FLT(y[1], 15.0F, 1.0e-5F, "cla_gbamv conj-trans stored y1");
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
        float _Complex ab[1] = {0.0F + 0.0F * _Complex_I};
        float _Complex x[1] = {0.0F + 0.0F * _Complex_I};
        float y[1] = {FLT_MIN};

        cla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], -4.0F * FLT_MIN, 0.0F, "cla_gbamv safe1 sign");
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
        float _Complex ab[1] = {5.0F + 6.0F * _Complex_I};
        float _Complex x[1] = {-3.0F + 2.0F * _Complex_I};
        float y[1] = {-7.0F};

        cla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], -7.0F, 0.0F, "cla_gbamv quick return");
    }
}

int main(void) {
    srand(42);
    test_cla_gbamv_basic();
    print_test_summary("cla_gbamv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
