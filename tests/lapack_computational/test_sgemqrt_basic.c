/* Test for sgemqrt_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_sgemqrt_basic(void) {
    TEST_SUITE("sgemqrt_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char side = 'N';
        char trans = 'N';
        int m = 0;
        int n = 0;
        int k = 0;
        int nb = 0;
        float v[1] = {1.0F};
        int ldv = 0;
        float t[1] = {2.0F};
        int ldt = 0;
        float c[1] = {3.0F};
        int ldc = 0;
        float work[1] = {4.0F};
        int info = 0;

        sgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-1, info, "sgemqrt_ invalid side info");

        side = 'L';
        trans = 'X';
        info = 0;
        sgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-2, info, "sgemqrt_ invalid trans info");

        trans = 'N';
        m = -1;
        info = 0;
        sgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-3, info, "sgemqrt_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        sgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-4, info, "sgemqrt_ negative n info");

        m = 1;
        n = 1;
        ldc = 0;
        info = 0;
        sgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);
        ASSERT_EQ_INT(-11, info, "sgemqrt_ short ldc info");
    }

    TEST_CASE("valid input succeeds and leaves operands unchanged despite ignored parameters");
    {
        char side = 'R';
        char trans = 'T';
        int m = 2;
        int n = 3;
        int k = -7;
        int nb = -5;
        float v[1] = {1.0F};
        int ldv = 0;
        float t[1] = {2.0F};
        int ldt = 0;
        float c[6] = {9.0F, 8.0F, 7.0F, 6.0F, 5.0F, 4.0F};
        int ldc = 2;
        float work[3] = {3.0F, 2.0F, 1.0F};
        int info = -1;

        sgemqrt_(&side, &trans, &m, &n, &k, &nb, v, &ldv, t, &ldt, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "sgemqrt_ valid info");
        ASSERT_EQ_FLT(9.0F, c[0], 0.0F, "sgemqrt_ valid preserves c[0]");
        ASSERT_EQ_FLT(8.0F, c[1], 0.0F, "sgemqrt_ valid preserves c[1]");
        ASSERT_EQ_FLT(7.0F, c[2], 0.0F, "sgemqrt_ valid preserves c[2]");
        ASSERT_EQ_FLT(6.0F, c[3], 0.0F, "sgemqrt_ valid preserves c[3]");
        ASSERT_EQ_FLT(5.0F, c[4], 0.0F, "sgemqrt_ valid preserves c[4]");
        ASSERT_EQ_FLT(4.0F, c[5], 0.0F, "sgemqrt_ valid preserves c[5]");
        ASSERT_EQ_FLT(3.0F, work[0], 0.0F, "sgemqrt_ valid preserves work[0]");
        ASSERT_EQ_FLT(2.0F, work[1], 0.0F, "sgemqrt_ valid preserves work[1]");
        ASSERT_EQ_FLT(1.0F, work[2], 0.0F, "sgemqrt_ valid preserves work[2]");
    }
}

int main(void) {
    srand(42);
    test_sgemqrt_basic();
    print_test_summary("sgemqrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
