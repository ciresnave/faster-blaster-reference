/* Test for sgeqf2_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_sgeqf2_basic(void) {
    TEST_SUITE("sgeqf2_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 1;
        float tau[1] = {2.0F};
        float work[1] = {3.0F};
        int info = 0;

        sgeqf2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(-1, info, "sgeqf2_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        sgeqf2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(-2, info, "sgeqf2_ negative n info");

        m = 1;
        n = 1;
        lda = 0;
        info = 0;
        sgeqf2_(&m, &n, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(-4, info, "sgeqf2_ short lda info");
    }

    TEST_CASE("k equals zero returns success without modifying tau or work");
    {
        int m = 0;
        int n = 2;
        float a[1] = {5.0F};
        int lda = 0;
        float tau[1] = {6.0F};
        float work[1] = {7.0F};
        int info = -1;

        sgeqf2_(&m, &n, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(0, info, "sgeqf2_ zero-k info");
        ASSERT_EQ_FLT(6.0F, tau[0], 0.0F, "sgeqf2_ zero-k preserves tau");
        ASSERT_EQ_FLT(7.0F, work[0], 0.0F, "sgeqf2_ zero-k preserves work");
    }

    TEST_CASE("small matrix follows the implemented reflector sequence");
    {
        int m = 2;
        int n = 2;
        float a_geqf2[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float expected_a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float tau_geqf2[2] = {0.0F, 0.0F};
        float expected_tau[2] = {0.0F, 0.0F};
        float work_geqf2[2] = {0.0F, 0.0F};
        float work_expected[2] = {0.0F, 0.0F};
        int info_geqf2 = -1;
        int rows_below = 2;
        int inc = 1;
        int cols_right = 1;
        char side = 'L';
        float saved = 0.0F;

        sgeqf2_(&m, &n, a_geqf2, &lda, tau_geqf2, work_geqf2, &info_geqf2);

        slarfg_(&rows_below, &expected_a[0], &expected_a[1], &inc, &expected_tau[0]);
        saved = expected_a[0];
        expected_a[0] = 1.0F;
        slarf_(&side, &rows_below, &cols_right, &expected_a[0], &inc, &expected_tau[0], &expected_a[2], &lda,
               work_expected);
        expected_a[0] = saved;
        expected_tau[1] = 0.0F;

        ASSERT_EQ_INT(0, info_geqf2, "sgeqf2_ small info");
        ASSERT_EQ_FLT(expected_a[0], a_geqf2[0], 1e-6F, "sgeqf2_ small a[0]");
        ASSERT_EQ_FLT(expected_a[1], a_geqf2[1], 1e-6F, "sgeqf2_ small a[1]");
        ASSERT_EQ_FLT(expected_a[2], a_geqf2[2], 1e-6F, "sgeqf2_ small a[2]");
        ASSERT_EQ_FLT(expected_a[3], a_geqf2[3], 1e-6F, "sgeqf2_ small a[3]");
        ASSERT_EQ_FLT(expected_tau[0], tau_geqf2[0], 1e-6F, "sgeqf2_ small tau[0]");
        ASSERT_EQ_FLT(expected_tau[1], tau_geqf2[1], 0.0F, "sgeqf2_ small tau[1]");
    }
}

int main(void) {
    srand(42);
    test_sgeqf2_basic();
    print_test_summary("sgeqf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
