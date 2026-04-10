/* Tests for clarf_ */
#include "../test_common.h"
#include <stdlib.h>

extern void clarf_(char *side, char *trans, int *m, int *n, float _Complex *v, int *incv, float _Complex *tau,
                   float _Complex *c, int *ldc);

static void test_clarf_basic(void) {
    TEST_SUITE("clarf_ basic");

    TEST_CASE("Quick return for zero dimensions");
    {
        char side = 'L';
        char trans = 'N';
        int m = 0;
        int n = 0;
        int incv = 1;
        int ldc = 1;
        float _Complex tau = 1.0F + (0.0F * _Complex_I);

        clarf_(&side, &trans, &m, &n, NULL, &incv, &tau, NULL, &ldc);
        ASSERT_TRUE(1, "clarf_ quick return");
    }

    TEST_CASE("Apply left reflector");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        float _Complex v[2] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex tau = 1.0F + (0.0F * _Complex_I);
        float _Complex c[4] = {1.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I),
                               4.0F + (1.0F * _Complex_I)};

        clarf_(&side, &trans, &m, &n, v, &incv, &tau, c, &ldc);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-6F, "clarf left c00 real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "clarf left c00 imag");
        ASSERT_EQ_FLT(crealf(c[1]), 2.0F, 1.0e-6F, "clarf left c10 real");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-6F, "clarf left c10 imag");
        ASSERT_EQ_FLT(crealf(c[2]), 0.0F, 1.0e-6F, "clarf left c01 real");
        ASSERT_EQ_FLT(cimagf(c[2]), 0.0F, 1.0e-6F, "clarf left c01 imag");
        ASSERT_EQ_FLT(crealf(c[3]), 4.0F, 1.0e-6F, "clarf left c11 real");
        ASSERT_EQ_FLT(cimagf(c[3]), 1.0F, 1.0e-6F, "clarf left c11 imag");
    }

    TEST_CASE("Apply right reflector and tau zero");
    {
        char side = 'R';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        float _Complex v[2] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex tau = 1.0F + (0.0F * _Complex_I);
        float _Complex zero_tau = 0.0F + (0.0F * _Complex_I);
        float _Complex c[4] = {1.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I),
                               4.0F + (1.0F * _Complex_I)};
        float _Complex unchanged[4] = {5.0F + (0.0F * _Complex_I), 6.0F + (1.0F * _Complex_I),
                                       7.0F + (0.0F * _Complex_I), 8.0F + (1.0F * _Complex_I)};

        clarf_(&side, &trans, &m, &n, v, &incv, &tau, c, &ldc);
        clarf_(&side, &trans, &m, &n, v, &incv, &zero_tau, unchanged, &ldc);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-6F, "clarf right c00 real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "clarf right c00 imag");
        ASSERT_EQ_FLT(crealf(c[1]), 0.0F, 1.0e-6F, "clarf right c10 real");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-6F, "clarf right c10 imag");
        ASSERT_EQ_FLT(crealf(c[2]), 3.0F, 1.0e-6F, "clarf right c01 real");
        ASSERT_EQ_FLT(cimagf(c[2]), 0.0F, 1.0e-6F, "clarf right c01 imag");
        ASSERT_EQ_FLT(crealf(c[3]), 4.0F, 1.0e-6F, "clarf right c11 real");
        ASSERT_EQ_FLT(cimagf(c[3]), 1.0F, 1.0e-6F, "clarf right c11 imag");
        ASSERT_EQ_FLT(crealf(unchanged[0]), 5.0F, 1.0e-6F, "clarf tau zero c00 real");
        ASSERT_EQ_FLT(cimagf(unchanged[1]), 1.0F, 1.0e-6F, "clarf tau zero c10 imag");
    }
}

int main(void) {
    srand(42);
    test_clarf_basic();
    print_test_summary("clarf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
