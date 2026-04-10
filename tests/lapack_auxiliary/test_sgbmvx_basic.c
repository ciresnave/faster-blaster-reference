/* Deterministic tests for sgbmvx_ */
#include "../test_common.h"

extern void sgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x,
                    int *incx, float *beta, float *y, int *incy);

static void test_sgbmvx_basic(void) {
    TEST_SUITE("sgbmvx_ basic");
    TEST_CASE("No-trans applies banded multiply with beta scaling");
    {
        char trans = 'N';
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        float alpha = 2.0F;
        float beta = 0.5F;
        float ab[9] = {0.0F, 1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 0.0F};
        float x[3] = {1.0F, 2.0F, 3.0F};
        float y[3] = {10.0F, 20.0F, 30.0F};

        sgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], 19.0F, 1.0e-5F, "sgbmvx row0");
        ASSERT_EQ_FLT(y[1], 66.0F, 1.0e-5F, "sgbmvx row1");
        ASSERT_EQ_FLT(y[2], 77.0F, 1.0e-5F, "sgbmvx row2");
    }
    TEST_CASE("Transpose handles negative output stride");
    {
        char trans = 'T';
        int m = 3;
        int n = 2;
        int kl = 1;
        int ku = 0;
        int ldab = 2;
        int incx = -1;
        int incy = -1;
        float alpha = 1.0F;
        float beta = 0.5F;
        float ab[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float x[3] = {5.0F, -1.0F, 2.0F};
        float y[2] = {10.0F, 20.0F};

        sgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], 22.0F, 1.0e-5F, "sgbmvx stored y0");
        ASSERT_EQ_FLT(y[1], 10.0F, 1.0e-5F, "sgbmvx stored y1");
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
        float alpha = 0.0F;
        float beta = 1.0F;
        float ab[2] = {4.0F, 5.0F};
        float x[2] = {7.0F, 8.0F};
        float y[2] = {-3.0F, 9.0F};

        sgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(y[0], -3.0F, 1.0e-5F, "sgbmvx quick return y0");
        ASSERT_EQ_FLT(y[1], 9.0F, 1.0e-5F, "sgbmvx quick return y1");
    }
}

int main(void) {
    srand(42);
    test_sgbmvx_basic();
    print_test_summary("sgbmvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
