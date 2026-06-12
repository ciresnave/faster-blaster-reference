/* Test for sgeqfb_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_sgeqfb_basic(void) {
    TEST_SUITE("sgeqfb_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 1;
        float t[1] = {2.0F};
        int ldt = 1;
        float work[1] = {3.0F};
        int lwork = 1;
        int info = 0;

        sgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "sgeqfb_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        sgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "sgeqfb_ negative n info");

        m = 1;
        n = 1;
        lda = 0;
        info = 0;
        sgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "sgeqfb_ short lda info");

        lda = 1;
        ldt = 0;
        info = 0;
        sgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);
        ASSERT_EQ_INT(-6, info, "sgeqfb_ short ldt info");
    }

    TEST_CASE("workspace query returns k times blocksize");
    {
        int m = 3;
        int n = 2;
        float a[6] = {0.0F};
        int lda = 3;
        float t[4] = {0.0F};
        int ldt = 2;
        float work[1] = {-1.0F};
        int lwork = -1;
        int info = -1;

        sgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgeqfb_ workspace query info");
        ASSERT_EQ_FLT(64.0F, work[0], 0.0F, "sgeqfb_ workspace query size");
    }

    TEST_CASE("k equals zero returns without modifying inputs");
    {
        int m = 0;
        int n = 2;
        float a[1] = {5.0F};
        int lda = 0;
        float t[1] = {6.0F};
        int ldt = 0;
        float work[1] = {7.0F};
        int lwork = 1;
        int info = -1;

        sgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgeqfb_ zero-k info");
        ASSERT_EQ_FLT(5.0F, a[0], 0.0F, "sgeqfb_ zero-k preserves a");
        ASSERT_EQ_FLT(6.0F, t[0], 0.0F, "sgeqfb_ zero-k preserves t");
        ASSERT_EQ_FLT(7.0F, work[0], 0.0F, "sgeqfb_ zero-k preserves work");
    }

    TEST_CASE("small inputs match sgeqr2 delegation path");
    {
        int m = 2;
        int n = 2;
        float a_geqfb[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float a_geqr2[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float t_geqfb[2] = {0.0F, 0.0F};
        float t_geqr2[2] = {0.0F, 0.0F};
        int ldt = 2;
        float work_geqfb[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work_geqr2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int lwork = 4;
        int info_geqfb = -1;
        int info_geqr2 = -1;

        sgeqfb_(&m, &n, a_geqfb, &lda, t_geqfb, &ldt, work_geqfb, &lwork, &info_geqfb);
        sgeqr2_(&m, &n, a_geqr2, &lda, t_geqr2, work_geqr2, &info_geqr2);

        ASSERT_EQ_INT(0, info_geqfb, "sgeqfb_ small info");
        ASSERT_EQ_INT(info_geqr2, info_geqfb, "sgeqfb_ matches sgeqr2 info");
        ASSERT_EQ_FLT(a_geqr2[0], a_geqfb[0], 1e-6F, "sgeqfb_ matches sgeqr2 a[0]");
        ASSERT_EQ_FLT(a_geqr2[1], a_geqfb[1], 1e-6F, "sgeqfb_ matches sgeqr2 a[1]");
        ASSERT_EQ_FLT(a_geqr2[2], a_geqfb[2], 1e-6F, "sgeqfb_ matches sgeqr2 a[2]");
        ASSERT_EQ_FLT(a_geqr2[3], a_geqfb[3], 1e-6F, "sgeqfb_ matches sgeqr2 a[3]");
        ASSERT_EQ_FLT(t_geqr2[0], t_geqfb[0], 1e-6F, "sgeqfb_ matches sgeqr2 tau[0]");
        ASSERT_EQ_FLT(t_geqr2[1], t_geqfb[1], 1e-6F, "sgeqfb_ matches sgeqr2 tau[1]");
    }
}

int main(void) {
    srand(42);
    test_sgeqfb_basic();
    print_test_summary("sgeqfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
