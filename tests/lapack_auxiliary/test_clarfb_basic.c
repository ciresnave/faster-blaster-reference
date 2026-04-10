/* Tests for clarfb_ */
#include "../test_common.h"
#include <stdlib.h>

extern void clarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float _Complex *v,
                    int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc, float _Complex *work,
                    int *ldwork);

static void test_clarfb_basic(void) {
    TEST_SUITE("clarfb_ basic");

    TEST_CASE("Quick return for zero dimensions");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 0;
        int n = 0;
        int k = 0;
        int ldv = 1;
        int ldt = 1;
        int ldc = 1;
        int ldwork = 1;
        float _Complex v[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex t[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex c[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        clarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
        ASSERT_TRUE(1, "clarfb_ quick return");
    }

    TEST_CASE("Apply left block reflector");
    {
        char side = 'L';
        char trans = 'N';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        float _Complex v[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        float _Complex t[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.5F + (0.25F * _Complex_I)};
        float _Complex c[4] = {1.0F + (1.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I),
                               4.0F + (0.0F * _Complex_I)};
        float _Complex work[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                  0.0F + (0.0F * _Complex_I)};

        clarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-6F, "clarfb left c00 real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "clarfb left c00 imag");
        ASSERT_EQ_FLT(crealf(c[1]), 1.0F, 1.0e-6F, "clarfb left c10 real");
        ASSERT_EQ_FLT(cimagf(c[1]), -0.5F, 1.0e-6F, "clarfb left c10 imag");
        ASSERT_EQ_FLT(crealf(c[2]), 0.0F, 1.0e-6F, "clarfb left c01 real");
        ASSERT_EQ_FLT(cimagf(c[2]), 0.0F, 1.0e-6F, "clarfb left c01 imag");
        ASSERT_EQ_FLT(crealf(c[3]), 2.0F, 1.0e-6F, "clarfb left c11 real");
        ASSERT_EQ_FLT(cimagf(c[3]), -1.0F, 1.0e-6F, "clarfb left c11 imag");
    }

    TEST_CASE("Apply right conjugate-transpose block reflector and zero T");
    {
        char side = 'R';
        char trans = 'C';
        char direct = 'F';
        char storev = 'C';
        int m = 2;
        int n = 2;
        int k = 2;
        int ldv = 2;
        int ldt = 2;
        int ldc = 2;
        int ldwork = 2;
        float _Complex v[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        float _Complex t[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.5F + (0.25F * _Complex_I)};
        float _Complex zero_t[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                    0.0F + (0.0F * _Complex_I)};
        float _Complex c[4] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),
                               4.0F + (0.0F * _Complex_I)};
        float _Complex unchanged[4] = {5.0F + (0.0F * _Complex_I), 6.0F + (1.0F * _Complex_I),
                                       7.0F + (0.0F * _Complex_I), 8.0F + (-1.0F * _Complex_I)};
        float _Complex work[4] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                  0.0F + (0.0F * _Complex_I)};

        clarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
        clarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, zero_t, &ldt, unchanged, &ldc, work, &ldwork);

        ASSERT_EQ_FLT(crealf(c[0]), 0.0F, 1.0e-6F, "clarfb right c00 real");
        ASSERT_EQ_FLT(cimagf(c[0]), 0.0F, 1.0e-6F, "clarfb right c00 imag");
        ASSERT_EQ_FLT(crealf(c[1]), 0.0F, 1.0e-6F, "clarfb right c10 real");
        ASSERT_EQ_FLT(cimagf(c[1]), 0.0F, 1.0e-6F, "clarfb right c10 imag");
        ASSERT_EQ_FLT(crealf(c[2]), 1.0F, 1.0e-6F, "clarfb right c01 real");
        ASSERT_EQ_FLT(cimagf(c[2]), 0.5F, 1.0e-6F, "clarfb right c01 imag");
        ASSERT_EQ_FLT(crealf(c[3]), 2.0F, 1.0e-6F, "clarfb right c11 real");
        ASSERT_EQ_FLT(cimagf(c[3]), 1.0F, 1.0e-6F, "clarfb right c11 imag");
        ASSERT_EQ_FLT(crealf(unchanged[0]), 5.0F, 1.0e-6F, "clarfb zero T c00 real");
        ASSERT_EQ_FLT(cimagf(unchanged[1]), 1.0F, 1.0e-6F, "clarfb zero T c10 imag");
        ASSERT_EQ_FLT(crealf(unchanged[2]), 7.0F, 1.0e-6F, "clarfb zero T c01 real");
        ASSERT_EQ_FLT(cimagf(unchanged[3]), -1.0F, 1.0e-6F, "clarfb zero T c11 imag");
    }
}

int main(void) {
    srand(42);
    test_clarfb_basic();
    print_test_summary("clarfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
