/* Test for sorber_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sorber_(int *m, int *n, float *a, int *lda, float *b, float *x, float *itol, int *niter, float *residual, float *info);

static void test_sorber_basic(void) {
    TEST_SUITE("sorber_ basic");

    TEST_CASE("invalid dimensions report the documented argument index through info");
    {
        int m = -1;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 1;
        float b[1] = {2.0F};
        float x[1] = {3.0F};
        float itol = 1.0E-6F;
        int niter = 1;
        float residual = -1.0F;
        float info = 0.0F;

        sorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);
        ASSERT_EQ_FLT(info, -1.0F, 0.0F, "sorber_ negative m info");

        m = 1;
        n = 2;
        info = 0.0F;
        sorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);
        ASSERT_EQ_FLT(info, -2.0F, 0.0F, "sorber_ n greater than m info");

        n = 1;
        lda = 0;
        info = 0.0F;
        sorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);
        ASSERT_EQ_FLT(info, -4.0F, 0.0F, "sorber_ short lda info");
    }

    TEST_CASE("empty system returns zero residual and preserves x storage when n is zero");
    {
        int m = 0;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 1;
        float b[1] = {2.0F};
        float x[1] = {3.0F};
        float itol = 1.0E-6F;
        int niter = 5;
        float residual = -1.0F;
        float info = -1.0F;

        sorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);

        ASSERT_EQ_FLT(info, 0.0F, 0.0F, "sorber_ empty system info");
        ASSERT_EQ_FLT(residual, 0.0F, 0.0F, "sorber_ empty system residual");
        ASSERT_EQ_FLT(x[0], 3.0F, 0.0F, "sorber_ empty system preserves x storage");
    }

    TEST_CASE("diagonal system converges in one Jacobi-like iteration");
    {
        int m = 2;
        int n = 2;
        float a[4] = {2.0F, 0.0F, 0.0F, 4.0F};
        int lda = 2;
        float b[2] = {4.0F, 8.0F};
        float x[2] = {9.0F, 9.0F};
        float itol = 0.0F;
        int niter = 1;
        float residual = -1.0F;
        float info = -1.0F;

        sorber_(&m, &n, a, &lda, b, x, &itol, &niter, &residual, &info);

        ASSERT_EQ_FLT(info, 0.0F, 0.0F, "sorber_ diagonal solve info");
        ASSERT_EQ_FLT(x[0], 2.0F, 1.0E-6F, "sorber_ diagonal solve x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0E-6F, "sorber_ diagonal solve x[1]");
        ASSERT_EQ_FLT(residual, 0.0F, 1.0E-6F, "sorber_ diagonal solve residual");
    }
}

int main(void) {
    srand(42);
    test_sorber_basic();
    print_test_summary("sorber_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
