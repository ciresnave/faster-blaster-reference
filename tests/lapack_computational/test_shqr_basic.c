/* Deterministic tests for shqr_. */
#include "../test_common.h"
#include <stdlib.h>

extern void shqr_(int *m, int *n, float *h, int *ldh, float *tau, int *info);

static void test_shqr_basic(void) {
    TEST_SUITE("shqr_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        int m = -1;
        int n = 0;
        int ldh = 1;
        int info = 0;
        float h[1] = {0.0F};
        float tau[1] = {0.0F};

        shqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, -1, "shqr_ rejects negative m");

        m = 1;
        n = -1;
        info = 0;
        shqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, -2, "shqr_ rejects negative n");
    }

    TEST_CASE("1x1 factorization leaves positive scalar unchanged");
    {
        int m = 1;
        int n = 1;
        int ldh = 1;
        int info = -1;
        float h[1] = {3.0F};
        float tau[1] = {-1.0F};

        shqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, 0, "shqr_ accepts 1x1 input");
        ASSERT_EQ_FLT(h[0], 3.0F, 1.0e-6F, "shqr_ keeps positive 1x1 diagonal entry");
        ASSERT_EQ_FLT(tau[0], 0.0F, 1.0e-6F, "shqr_ returns zero reflector for positive 1x1 input");
    }

    TEST_CASE("2x1 factorization stores Householder vector and tau");
    {
        int m = 2;
        int n = 1;
        int ldh = 2;
        int info = -1;
        float h[2] = {3.0F, 4.0F};
        float tau[1] = {0.0F};

        shqr_(&m, &n, h, &ldh, tau, &info);
        ASSERT_EQ_INT(info, 0, "shqr_ accepts 2x1 input");
        ASSERT_EQ_FLT(h[0], -5.0F, 1.0e-5F, "shqr_ stores the reflected R entry");
        ASSERT_EQ_FLT(h[1], 0.5F, 1.0e-6F, "shqr_ stores the Householder vector below the diagonal");
        ASSERT_EQ_FLT(tau[0], 1.6F, 1.0e-5F, "shqr_ returns the expected Householder scalar");
    }
}

int main(void) {
    srand(42);
    test_shqr_basic();
    print_test_summary("shqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
