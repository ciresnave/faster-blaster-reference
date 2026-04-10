/* Tests for dlarfb_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double *v, int *ldv,
                    double *t, int *ldt, double *c, int *ldc, double *work, int *ldwork);

static void test_dlarfb_basic(void) {
    TEST_SUITE("dlarfb_ basic");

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
        double v[1] = {0.0};
        double t[1] = {0.0};
        double c[1] = {0.0};
        double work[1] = {0.0};

        dlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
        ASSERT_TRUE(1, "dlarfb_ quick return");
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
        double v[4] = {1.0, 0.0, 0.0, 1.0};
        double t[4] = {1.0, 0.0, 0.0, 0.5};
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarfb left c00");
        ASSERT_EQ_DBL(c[1], 1.0, 1.0e-12, "dlarfb left c10");
        ASSERT_EQ_DBL(c[2], 0.0, 1.0e-12, "dlarfb left c01");
        ASSERT_EQ_DBL(c[3], 2.0, 1.0e-12, "dlarfb left c11");
    }

    TEST_CASE("Apply right block reflector and zero T");
    {
        char side = 'R';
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
        double v[4] = {1.0, 0.0, 0.0, 1.0};
        double t[4] = {1.0, 0.0, 0.0, 0.5};
        double zero_t[4] = {0.0, 0.0, 0.0, 0.0};
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double unchanged[4] = {5.0, 6.0, 7.0, 8.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
        dlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, zero_t, &ldt, unchanged, &ldc, work, &ldwork);

        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarfb right c00");
        ASSERT_EQ_DBL(c[1], 0.0, 1.0e-12, "dlarfb right c10");
        ASSERT_EQ_DBL(c[2], 1.5, 1.0e-12, "dlarfb right c01");
        ASSERT_EQ_DBL(c[3], 2.0, 1.0e-12, "dlarfb right c11");
        ASSERT_EQ_DBL(unchanged[0], 5.0, 1.0e-12, "dlarfb zero T c00");
        ASSERT_EQ_DBL(unchanged[1], 6.0, 1.0e-12, "dlarfb zero T c10");
        ASSERT_EQ_DBL(unchanged[2], 7.0, 1.0e-12, "dlarfb zero T c01");
        ASSERT_EQ_DBL(unchanged[3], 8.0, 1.0e-12, "dlarfb zero T c11");
    }
}

int main(void) {
    srand(42);
    test_dlarfb_basic();
    print_test_summary("dlarfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
