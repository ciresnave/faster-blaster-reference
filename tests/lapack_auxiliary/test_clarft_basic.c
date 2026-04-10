/* Tests for clarft_ */
#include "../test_common.h"
#include <stdlib.h>

extern void clarft_(char *direct, char *storev, int *n, int *k, float _Complex *v, int *ldv, float _Complex *tau,
                    float _Complex *t, int *ldt);

static void test_clarft_basic(void) {
    TEST_SUITE("clarft_ basic");

    TEST_CASE("k=1 copies tau to T");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 1;
        int ldv = 3;
        int ldt = 1;
        float _Complex v[3] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {1.25F + (0.5F * _Complex_I)};
        float _Complex t[1] = {0.0F + (0.0F * _Complex_I)};

        clarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(crealf(t[0]), 1.25F, 1.0e-6F, "clarft basic real");
        ASSERT_EQ_FLT(cimagf(t[0]), 0.5F, 1.0e-6F, "clarft basic imag");
    }

    TEST_CASE("Zero tau yields zero T");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 1;
        int ldv = 3;
        int ldt = 1;
        float _Complex v[3] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I)};
        float _Complex tau[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex t[1] = {9.0F + (4.0F * _Complex_I)};

        clarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(crealf(t[0]), 0.0F, 1.0e-6F, "clarft zero tau real");
        ASSERT_EQ_FLT(cimagf(t[0]), 0.0F, 1.0e-6F, "clarft zero tau imag");
    }

    TEST_CASE("Orthogonal reflectors stay diagonal");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 2;
        int ldv = 3;
        int ldt = 2;
        float _Complex v[6] = {1.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float _Complex tau[2] = {2.0F + (1.0F * _Complex_I), 3.0F - (0.5F * _Complex_I)};
        float _Complex t[4] = {-1.0F + (0.0F * _Complex_I), -1.0F + (0.0F * _Complex_I), -1.0F + (0.0F * _Complex_I),
                               -1.0F + (0.0F * _Complex_I)};

        clarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_FLT(crealf(t[0]), 2.0F, 1.0e-6F, "clarft orthogonal t00 real");
        ASSERT_EQ_FLT(cimagf(t[0]), 1.0F, 1.0e-6F, "clarft orthogonal t00 imag");
        ASSERT_EQ_FLT(crealf(t[1]), 0.0F, 1.0e-6F, "clarft orthogonal t10 real");
        ASSERT_EQ_FLT(cimagf(t[1]), 0.0F, 1.0e-6F, "clarft orthogonal t10 imag");
        ASSERT_EQ_FLT(crealf(t[2]), 0.0F, 1.0e-6F, "clarft orthogonal t01 real");
        ASSERT_EQ_FLT(cimagf(t[2]), 0.0F, 1.0e-6F, "clarft orthogonal t01 imag");
        ASSERT_EQ_FLT(crealf(t[3]), 3.0F, 1.0e-6F, "clarft orthogonal t11 real");
        ASSERT_EQ_FLT(cimagf(t[3]), -0.5F, 1.0e-6F, "clarft orthogonal t11 imag");
    }
}

int main(void) {
    srand(42);
    test_clarft_basic();
    print_test_summary("clarft_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
