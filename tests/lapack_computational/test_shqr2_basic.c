/* Deterministic tests for shqr2_. */
#include "../test_common.h"
#include <stdlib.h>

extern void shqr2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);

static void test_shqr2_basic(void) {
    TEST_SUITE("shqr2_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        int m = -1;
        int n = 0;
        int lda = 1;
        int info = 0;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        shqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -1, "shqr2_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        shqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "shqr2_ rejects negative n");
    }

    TEST_CASE("1x1 factorization returns zero reflector");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int info = -1;
        float a[1] = {3.0F};
        float tau[1] = {-1.0F};
        float work[1] = {0.0F};

        shqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "shqr2_ accepts 1x1 input");
        ASSERT_EQ_FLT(a[0], 3.0F, 1.0e-6F, "shqr2_ leaves the 1x1 entry unchanged");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0e-6F, "shqr2_ returns zero reflector for 1x1 input");
    }

    TEST_CASE("2x1 factorization stores Householder vector and tau");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int info = -1;
        float a[2] = {3.0F, 4.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        shqr2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "shqr2_ accepts 2x1 input");
        ASSERT_EQ_FLT(a[0], -5.0F, 1.0e-5F, "shqr2_ stores the reflected R entry");
        ASSERT_EQ_FLT(a[1], 0.5F, 1.0e-6F, "shqr2_ stores the Householder vector below the diagonal");
        ASSERT_EQ_FLT(tau[0], 1.6F, 1.0e-5F, "shqr2_ returns the expected Householder scalar");
    }
}

int main(void) {
    srand(42);
    test_shqr2_basic();
    print_test_summary("shqr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
