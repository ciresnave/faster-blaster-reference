/* Test for dgemqrt_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_dgemqrt_basic(void) {
    TEST_SUITE("dgemqrt_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char side = 'N';
        char trans = 'N';
        int m = 0;
        int n = 0;
        int k = 0;
        int nb = 0;
        double v[1] = {1.0};
        int ldv = 0;
        double t[1] = {2.0};
        int ldt = 0;
        double c[1] = {3.0};
        int ldc = 0;
        double work[1] = {4.0};
        int info = 0;

        dgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-1, info, "dgemqrt_ invalid side info");

        side = 'L';
        trans = 'X';
        info = 0;
        dgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-2, info, "dgemqrt_ invalid trans info");

        trans = 'N';
        m = -1;
        info = 0;
        dgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-3, info, "dgemqrt_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        dgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-4, info, "dgemqrt_ negative n info");

        m = 1;
        n = 1;
        ldc = 0;
        info = 0;
        dgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-11, info, "dgemqrt_ short ldc info");
    }

    TEST_CASE("valid input succeeds and leaves operands unchanged despite ignored parameters");
    {
        char side = 'R';
        char trans = 'T';
        int m = 2;
        int n = 3;
        int k = -7;
        int nb = -5;
        double v[1] = {1.0};
        int ldv = 0;
        double t[1] = {2.0};
        int ldt = 0;
        double c[6] = {9.0, 8.0, 7.0, 6.0, 5.0, 4.0};
        int ldc = 2;
        double work[3] = {3.0, 2.0, 1.0};
        int info = -1;

        dgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "dgemqrt_ valid info");
        ASSERT_EQ_DBL(9.0, c[0], 0.0, "dgemqrt_ valid preserves c[0]");
        ASSERT_EQ_DBL(8.0, c[1], 0.0, "dgemqrt_ valid preserves c[1]");
        ASSERT_EQ_DBL(7.0, c[2], 0.0, "dgemqrt_ valid preserves c[2]");
        ASSERT_EQ_DBL(6.0, c[3], 0.0, "dgemqrt_ valid preserves c[3]");
        ASSERT_EQ_DBL(5.0, c[4], 0.0, "dgemqrt_ valid preserves c[4]");
        ASSERT_EQ_DBL(4.0, c[5], 0.0, "dgemqrt_ valid preserves c[5]");
        ASSERT_EQ_DBL(3.0, work[0], 0.0, "dgemqrt_ valid preserves work[0]");
        ASSERT_EQ_DBL(2.0, work[1], 0.0, "dgemqrt_ valid preserves work[1]");
        ASSERT_EQ_DBL(1.0, work[2], 0.0, "dgemqrt_ valid preserves work[2]");
    }
}

int main(void) {
    srand(42);
    test_dgemqrt_basic();
    print_test_summary("dgemqrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
