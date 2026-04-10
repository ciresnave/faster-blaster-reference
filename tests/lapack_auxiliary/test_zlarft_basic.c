/* Tests for zlarft_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zlarft_(char *direct, char *storev, int *n, int *k, double _Complex *v, int *ldv, double _Complex *tau,
                    double _Complex *t, int *ldt);

static void test_zlarft_basic(void) {
    TEST_SUITE("zlarft_ basic");

    TEST_CASE("k=1 copies tau to T");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 1;
        int ldv = 3;
        int ldt = 1;
        double _Complex v[3] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I)};
        double _Complex tau[1] = {1.25 + (0.5 * _Complex_I)};
        double _Complex t[1] = {0.0 + (0.0 * _Complex_I)};

        zlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(creal(t[0]), 1.25, 1.0e-12, "zlarft basic real");
        ASSERT_EQ_DBL(cimag(t[0]), 0.5, 1.0e-12, "zlarft basic imag");
    }

    TEST_CASE("Zero tau yields zero T");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 1;
        int ldv = 3;
        int ldt = 1;
        double _Complex v[3] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I)};
        double _Complex tau[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex t[1] = {9.0 + (4.0 * _Complex_I)};

        zlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(creal(t[0]), 0.0, 1.0e-12, "zlarft zero tau real");
        ASSERT_EQ_DBL(cimag(t[0]), 0.0, 1.0e-12, "zlarft zero tau imag");
    }

    TEST_CASE("Orthogonal reflectors stay diagonal");
    {
        char direct = 'F';
        char storev = 'C';
        int n = 3;
        int k = 2;
        int ldv = 3;
        int ldt = 2;
        double _Complex v[6] = {1.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double _Complex tau[2] = {2.0 + (1.0 * _Complex_I), 3.0 - (0.5 * _Complex_I)};
        double _Complex t[4] = {-1.0 + (0.0 * _Complex_I), -1.0 + (0.0 * _Complex_I), -1.0 + (0.0 * _Complex_I),
                                -1.0 + (0.0 * _Complex_I)};

        zlarft_(&direct, &storev, &n, &k, v, &ldv, tau, t, &ldt);

        ASSERT_EQ_DBL(creal(t[0]), 2.0, 1.0e-12, "zlarft orthogonal t00 real");
        ASSERT_EQ_DBL(cimag(t[0]), 1.0, 1.0e-12, "zlarft orthogonal t00 imag");
        ASSERT_EQ_DBL(creal(t[1]), 0.0, 1.0e-12, "zlarft orthogonal t10 real");
        ASSERT_EQ_DBL(cimag(t[1]), 0.0, 1.0e-12, "zlarft orthogonal t10 imag");
        ASSERT_EQ_DBL(creal(t[2]), 0.0, 1.0e-12, "zlarft orthogonal t01 real");
        ASSERT_EQ_DBL(cimag(t[2]), 0.0, 1.0e-12, "zlarft orthogonal t01 imag");
        ASSERT_EQ_DBL(creal(t[3]), 3.0, 1.0e-12, "zlarft orthogonal t11 real");
        ASSERT_EQ_DBL(cimag(t[3]), -0.5, 1.0e-12, "zlarft orthogonal t11 imag");
    }
}

int main(void) {
    srand(42);
    test_zlarft_basic();
    print_test_summary("zlarft_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
