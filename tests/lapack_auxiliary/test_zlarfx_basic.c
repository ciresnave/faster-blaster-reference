/* Tests for zlarfx_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zlarfx_(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv, double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work);

static void test_zlarfx_basic(void) {
    TEST_SUITE("zlarfx_ basic");

    TEST_CASE("Quick return for zero dimensions");
    {
        char side = 'L';
        char trans = 'N';
        int m = 0;
        int n = 0;
        int k = 0;
        double _Complex v[1] = {0.0 + (0.0 * _Complex_I)};
        int incv = 1;
        double _Complex tau[1] = {1.0 + (0.0 * _Complex_I)};
        double _Complex c[1] = {5.0 + (6.0 * _Complex_I)};
        int ldc = 1;
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zlarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);

        ASSERT_EQ_DBL(creal(c[0]), 5.0, 1.0e-12, "zlarfx quick return c real");
        ASSERT_EQ_DBL(cimag(c[0]), 6.0, 1.0e-12, "zlarfx quick return c imag");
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
        double _Complex v[2] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex tau[1] = {1.0 + (0.0 * _Complex_I)};
        double _Complex c[4] = {1.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I),
                                4.0 + (1.0 * _Complex_I)};
        double _Complex work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zlarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarfx left c00 real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarfx left c00 imag");
        ASSERT_EQ_DBL(creal(c[1]), 2.0, 1.0e-12, "zlarfx left c10 real");
        ASSERT_EQ_DBL(cimag(c[1]), 0.0, 1.0e-12, "zlarfx left c10 imag");
        ASSERT_EQ_DBL(creal(c[2]), 0.0, 1.0e-12, "zlarfx left c01 real");
        ASSERT_EQ_DBL(cimag(c[2]), 0.0, 1.0e-12, "zlarfx left c01 imag");
        ASSERT_EQ_DBL(creal(c[3]), 4.0, 1.0e-12, "zlarfx left c11 real");
        ASSERT_EQ_DBL(cimag(c[3]), 1.0, 1.0e-12, "zlarfx left c11 imag");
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
        double _Complex v[2] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex tau[1] = {1.0 + (0.0 * _Complex_I)};
        double _Complex zero_tau[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex c[4] = {1.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I),
                                4.0 + (1.0 * _Complex_I)};
        double _Complex unchanged[4] = {5.0 + (0.0 * _Complex_I), 6.0 + (1.0 * _Complex_I), 7.0 + (0.0 * _Complex_I),
                                        8.0 + (1.0 * _Complex_I)};
        double _Complex work[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zlarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);
        zlarfx_(&side, &trans, &m, &n, &k, v, &incv, zero_tau, unchanged, &ldc, work);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarfx right c00 real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarfx right c00 imag");
        ASSERT_EQ_DBL(creal(c[1]), 0.0, 1.0e-12, "zlarfx right c10 real");
        ASSERT_EQ_DBL(cimag(c[1]), 0.0, 1.0e-12, "zlarfx right c10 imag");
        ASSERT_EQ_DBL(creal(c[2]), 3.0, 1.0e-12, "zlarfx right c01 real");
        ASSERT_EQ_DBL(cimag(c[2]), 0.0, 1.0e-12, "zlarfx right c01 imag");
        ASSERT_EQ_DBL(creal(c[3]), 4.0, 1.0e-12, "zlarfx right c11 real");
        ASSERT_EQ_DBL(cimag(c[3]), 1.0, 1.0e-12, "zlarfx right c11 imag");
        ASSERT_EQ_DBL(creal(unchanged[0]), 5.0, 1.0e-12, "zlarfx zero tau c00 real");
        ASSERT_EQ_DBL(cimag(unchanged[1]), 1.0, 1.0e-12, "zlarfx zero tau c10 imag");
    }
}

int main(void) {
    srand(42);
    test_zlarfx_basic();
    print_test_summary("zlarfx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
