/* Tests for zlarf_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zlarf_(char *side, char *trans, int *m, int *n, double _Complex *v, int *incv, double _Complex *tau,
                   double _Complex *c, int *ldc);

static void test_zlarf_basic(void) {
    TEST_SUITE("zlarf_ basic");

    TEST_CASE("Quick return for zero dimensions");
    {
        char side = 'L';
        char trans = 'N';
        int m = 0;
        int n = 0;
        int incv = 1;
        int ldc = 1;
        double _Complex tau = 1.0 + (0.0 * _Complex_I);

        zlarf_(&side, &trans, &m, &n, NULL, &incv, &tau, NULL, &ldc);
        ASSERT_TRUE(1, "zlarf_ quick return");
    }

    TEST_CASE("Apply left reflector");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        double _Complex v[2] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex tau = 1.0 + (0.0 * _Complex_I);
        double _Complex c[4] = {1.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I),
                                4.0 + (1.0 * _Complex_I)};

        zlarf_(&side, &trans, &m, &n, v, &incv, &tau, c, &ldc);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarf left c00 real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarf left c00 imag");
        ASSERT_EQ_DBL(creal(c[1]), 2.0, 1.0e-12, "zlarf left c10 real");
        ASSERT_EQ_DBL(cimag(c[1]), 0.0, 1.0e-12, "zlarf left c10 imag");
        ASSERT_EQ_DBL(creal(c[2]), 0.0, 1.0e-12, "zlarf left c01 real");
        ASSERT_EQ_DBL(cimag(c[2]), 0.0, 1.0e-12, "zlarf left c01 imag");
        ASSERT_EQ_DBL(creal(c[3]), 4.0, 1.0e-12, "zlarf left c11 real");
        ASSERT_EQ_DBL(cimag(c[3]), 1.0, 1.0e-12, "zlarf left c11 imag");
    }

    TEST_CASE("Apply right reflector and tau zero");
    {
        char side = 'R';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        double _Complex v[2] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex tau = 1.0 + (0.0 * _Complex_I);
        double _Complex zero_tau = 0.0 + (0.0 * _Complex_I);
        double _Complex c[4] = {1.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I),
                                4.0 + (1.0 * _Complex_I)};
        double _Complex unchanged[4] = {5.0 + (0.0 * _Complex_I), 6.0 + (1.0 * _Complex_I), 7.0 + (0.0 * _Complex_I),
                                        8.0 + (1.0 * _Complex_I)};

        zlarf_(&side, &trans, &m, &n, v, &incv, &tau, c, &ldc);
        zlarf_(&side, &trans, &m, &n, v, &incv, &zero_tau, unchanged, &ldc);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarf right c00 real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarf right c00 imag");
        ASSERT_EQ_DBL(creal(c[1]), 0.0, 1.0e-12, "zlarf right c10 real");
        ASSERT_EQ_DBL(cimag(c[1]), 0.0, 1.0e-12, "zlarf right c10 imag");
        ASSERT_EQ_DBL(creal(c[2]), 3.0, 1.0e-12, "zlarf right c01 real");
        ASSERT_EQ_DBL(cimag(c[2]), 0.0, 1.0e-12, "zlarf right c01 imag");
        ASSERT_EQ_DBL(creal(c[3]), 4.0, 1.0e-12, "zlarf right c11 real");
        ASSERT_EQ_DBL(cimag(c[3]), 1.0, 1.0e-12, "zlarf right c11 imag");
        ASSERT_EQ_DBL(creal(unchanged[0]), 5.0, 1.0e-12, "zlarf tau zero c00 real");
        ASSERT_EQ_DBL(cimag(unchanged[1]), 1.0, 1.0e-12, "zlarf tau zero c10 imag");
    }
}

int main(void) {
    srand(42);
    test_zlarf_basic();
    print_test_summary("zlarf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
