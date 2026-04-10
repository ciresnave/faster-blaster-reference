/* Tests for zlarfb_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double _Complex *v,
                    int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc, double _Complex *work,
                    int *ldwork);

static void test_zlarfb_basic(void) {
    TEST_SUITE("zlarfb_ basic");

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
        double _Complex v[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex t[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex c[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
        ASSERT_TRUE(1, "zlarfb_ quick return");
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
        double _Complex v[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        double _Complex t[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.5 + (0.25 * _Complex_I)};
        double _Complex c[4] = {1.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I),
                                4.0 + (0.0 * _Complex_I)};
        double _Complex work[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                   0.0 + (0.0 * _Complex_I)};

        zlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarfb left c00 real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarfb left c00 imag");
        ASSERT_EQ_DBL(creal(c[1]), 1.0, 1.0e-12, "zlarfb left c10 real");
        ASSERT_EQ_DBL(cimag(c[1]), -0.5, 1.0e-12, "zlarfb left c10 imag");
        ASSERT_EQ_DBL(creal(c[2]), 0.0, 1.0e-12, "zlarfb left c01 real");
        ASSERT_EQ_DBL(cimag(c[2]), 0.0, 1.0e-12, "zlarfb left c01 imag");
        ASSERT_EQ_DBL(creal(c[3]), 2.0, 1.0e-12, "zlarfb left c11 real");
        ASSERT_EQ_DBL(cimag(c[3]), -1.0, 1.0e-12, "zlarfb left c11 imag");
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
        double _Complex v[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        double _Complex t[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.5 + (0.25 * _Complex_I)};
        double _Complex zero_t[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                     0.0 + (0.0 * _Complex_I)};
        double _Complex c[4] = {1.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                4.0 + (0.0 * _Complex_I)};
        double _Complex unchanged[4] = {5.0 + (0.0 * _Complex_I), 6.0 + (1.0 * _Complex_I), 7.0 + (0.0 * _Complex_I),
                                        8.0 + (-1.0 * _Complex_I)};
        double _Complex work[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                   0.0 + (0.0 * _Complex_I)};

        zlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
        zlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, zero_t, &ldt, unchanged, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(creal(c[0]), 0.0, 1.0e-12, "zlarfb right c00 real");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-12, "zlarfb right c00 imag");
        ASSERT_EQ_DBL(creal(c[1]), 0.0, 1.0e-12, "zlarfb right c10 real");
        ASSERT_EQ_DBL(cimag(c[1]), 0.0, 1.0e-12, "zlarfb right c10 imag");
        ASSERT_EQ_DBL(creal(c[2]), 1.0, 1.0e-12, "zlarfb right c01 real");
        ASSERT_EQ_DBL(cimag(c[2]), 0.5, 1.0e-12, "zlarfb right c01 imag");
        ASSERT_EQ_DBL(creal(c[3]), 2.0, 1.0e-12, "zlarfb right c11 real");
        ASSERT_EQ_DBL(cimag(c[3]), 1.0, 1.0e-12, "zlarfb right c11 imag");
        ASSERT_EQ_DBL(creal(unchanged[0]), 5.0, 1.0e-12, "zlarfb zero T c00 real");
        ASSERT_EQ_DBL(cimag(unchanged[1]), 1.0, 1.0e-12, "zlarfb zero T c10 imag");
        ASSERT_EQ_DBL(creal(unchanged[2]), 7.0, 1.0e-12, "zlarfb zero T c01 real");
        ASSERT_EQ_DBL(cimag(unchanged[3]), -1.0, 1.0e-12, "zlarfb zero T c11 imag");
    }
}

int main(void) {
    srand(42);
    test_zlarfb_basic();
    print_test_summary("zlarfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
