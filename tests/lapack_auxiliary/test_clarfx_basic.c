/* Tests for clarfx_ */
#include "../test_common.h"
#include <stdlib.h>

extern void clarfx_(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv, float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work);

static void test_clarfx_basic(void) {
    TEST_SUITE("clarfx_ basic");

    TEST_CASE("Quick return for zero dimensions");
    {
        char side = 'L';
        char trans = 'N';
        int m = 0;
        int n = 0;
        int k = 0;
        float _Complex v[1] = {0.0F + (0.0F * _Complex_I)};
        int incv = 1;
        float _Complex tau[1] = {1.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {5.0F + (6.0F * _Complex_I)};
        int ldc = 1;
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        clarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);

        ASSERT_EQ_FLT(crealf(c[0]), 5.0F, 1.0e-6F, "clarfx quick return c real");
        ASSERT_EQ_FLT(cimagf(c[0]), 6.0F, 1.0e-6F, "clarfx quick return c imag");
    }

    TEST_CASE("Apply left reflector");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 2;
        int incv = 1;
        int ldc = 2;
        float _Complex v[2] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {1.0F + (0.0F * _Complex_I)};
        float _Complex c[4] = {1.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I),
                               4.0F + (1.0F * _Complex_I)};
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        clarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-6F, "clarfx left c00 real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "clarfx left c00 imag");
        ASSERT_EQ_FLT(crealf(c[1]), 2.0F, 1.0e-6F, "clarfx left c10 real");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-6F, "clarfx left c10 imag");
        ASSERT_EQ_FLT(crealf(c[2]), 0.0F, 1.0e-6F, "clarfx left c01 real");
        ASSERT_EQ_FLT(cimagf(c[2]), 0.0F, 1.0e-6F, "clarfx left c01 imag");
        ASSERT_EQ_FLT(crealf(c[3]), 4.0F, 1.0e-6F, "clarfx left c11 real");
        ASSERT_EQ_FLT(cimagf(c[3]), 1.0F, 1.0e-6F, "clarfx left c11 imag");
    }

    TEST_CASE("Apply right reflector and tau zero");
    {
        char side = 'R';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 2;
        int incv = 1;
        int ldc = 2;
        float _Complex v[2] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {1.0F + (0.0F * _Complex_I)};
        float _Complex zero_tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex c[4] = {1.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I),
                               4.0F + (1.0F * _Complex_I)};
        float _Complex unchanged[4] = {5.0F + (0.0F * _Complex_I), 6.0F + (1.0F * _Complex_I),
                                       7.0F + (0.0F * _Complex_I), 8.0F + (1.0F * _Complex_I)};
        float _Complex work[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};

        clarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);
        clarfx_(&side, &trans, &m, &n, &k, v, &incv, zero_tau, unchanged, &ldc, work);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-6F, "clarfx right c00 real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "clarfx right c00 imag");
        ASSERT_EQ_FLT(crealf(c[1]), 0.0F, 1.0e-6F, "clarfx right c10 real");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-6F, "clarfx right c10 imag");
        ASSERT_EQ_FLT(crealf(c[2]), 3.0F, 1.0e-6F, "clarfx right c01 real");
        ASSERT_EQ_FLT(cimagf(c[2]), 0.0F, 1.0e-6F, "clarfx right c01 imag");
        ASSERT_EQ_FLT(crealf(c[3]), 4.0F, 1.0e-6F, "clarfx right c11 real");
        ASSERT_EQ_FLT(cimagf(c[3]), 1.0F, 1.0e-6F, "clarfx right c11 imag");
        ASSERT_EQ_FLT(crealf(unchanged[0]), 5.0F, 1.0e-6F, "clarfx zero tau c00 real");
        ASSERT_EQ_FLT(cimagf(unchanged[1]), 1.0F, 1.0e-6F, "clarfx zero tau c10 imag");
    }
}

int main(void) {
    srand(42);
    test_clarfx_basic();
    print_test_summary("clarfx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
