/* Deterministic tests for cgbmvx_ */
#include "../test_common.h"

extern void cgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, float _Complex *alpha, float _Complex *ab, int *ldab,
                    float _Complex *x, int *incx, float _Complex *beta, float _Complex *y, int *incy);

static void test_cgbmvx_basic(void) {
    TEST_SUITE("cgbmvx_ basic");
    TEST_CASE("No-trans applies complex banded multiply");
    {
        char trans = 'N';
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = (1.0F + (0.0F * _Complex_I));
        float _Complex beta = (0.0F + (0.0F * _Complex_I));
        float _Complex ab[6] = {(0.0F + (0.0F * _Complex_I)), (1.0F + (1.0F * _Complex_I)),
                                (3.0F + (0.0F * _Complex_I)), (2.0F - (1.0F * _Complex_I)),
                                (4.0F + (2.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float _Complex x[2] = {(1.0F + (1.0F * _Complex_I)), (2.0F - (1.0F * _Complex_I))};
        float _Complex y[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};

        cgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(crealf(y[0]), 3.0F, 1.0e-5F, "cgbmvx row0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), -2.0F, 1.0e-5F, "cgbmvx row0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 13.0F, 1.0e-5F, "cgbmvx row1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 3.0F, 1.0e-5F, "cgbmvx row1 imag");
    }
    TEST_CASE("Transpose preserves values without conjugation");
    {
        char trans = 'T';
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int incx = 1;
        int incy = 1;
        float _Complex alpha = (1.0F + (0.0F * _Complex_I));
        float _Complex beta = (0.0F + (0.0F * _Complex_I));
        float _Complex ab[6] = {(0.0F + (0.0F * _Complex_I)), (1.0F + (1.0F * _Complex_I)),
                                (3.0F + (0.0F * _Complex_I)), (2.0F - (1.0F * _Complex_I)),
                                (4.0F + (2.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float _Complex x[2] = {(1.0F + (1.0F * _Complex_I)), (2.0F - (1.0F * _Complex_I))};
        float _Complex y[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};

        cgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(crealf(y[0]), 6.0F, 1.0e-5F, "cgbmvx transpose y0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), -1.0F, 1.0e-5F, "cgbmvx transpose y0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 13.0F, 1.0e-5F, "cgbmvx transpose y1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 1.0F, 1.0e-5F, "cgbmvx transpose y1 imag");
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
        float _Complex alpha = (0.0F + (0.0F * _Complex_I));
        float _Complex beta = (1.0F + (0.0F * _Complex_I));
        float _Complex ab[2] = {(4.0F + (0.0F * _Complex_I)), (5.0F + (0.0F * _Complex_I))};
        float _Complex x[2] = {(7.0F + (0.0F * _Complex_I)), (8.0F + (0.0F * _Complex_I))};
        float _Complex y[2] = {(-3.0F + (2.0F * _Complex_I)), (9.0F - (1.0F * _Complex_I))};

        cgbmvx_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);

        ASSERT_EQ_FLT(crealf(y[0]), -3.0F, 1.0e-5F, "cgbmvx quick return y0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "cgbmvx quick return y0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 9.0F, 1.0e-5F, "cgbmvx quick return y1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), -1.0F, 1.0e-5F, "cgbmvx quick return y1 imag");
    }
}

int main(void) {
    srand(42);
    test_cgbmvx_basic();
    print_test_summary("cgbmvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
