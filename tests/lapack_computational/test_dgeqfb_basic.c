/* Test for dgeqfb_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dgeqfb_basic(void) {
    TEST_SUITE("dgeqfb_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        double a[1] = {1.0};
        int lda = 1;
        double t[1] = {2.0};
        int ldt = 1;
        double work[1] = {3.0};
        int lwork = 1;
        int info = 0;

        dgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dgeqfb_ negative m info");

        m = 0;
        n = -1;
        info = 0;
        dgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dgeqfb_ negative n info");

        m = 1;
        n = 1;
        lda = 0;
        info = 0;
        dgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);
        ASSERT_EQ_INT(-4, info, "dgeqfb_ short lda info");

        lda = 1;
        ldt = 0;
        info = 0;
        dgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);
        ASSERT_EQ_INT(-6, info, "dgeqfb_ short ldt info");
    }

    TEST_CASE("workspace query returns k times blocksize");
    {
        int m = 3;
        int n = 2;
        double a[6] = {0.0};
        int lda = 3;
        double t[4] = {0.0};
        int ldt = 2;
        double work[1] = {-1.0};
        int lwork = -1;
        int info = -1;

        dgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgeqfb_ workspace query info");
        ASSERT_EQ_DBL(64.0, work[0], 0.0, "dgeqfb_ workspace query size");
    }

    TEST_CASE("k equals zero returns without modifying inputs");
    {
        int m = 0;
        int n = 2;
        double a[1] = {5.0};
        int lda = 0;
        double t[1] = {6.0};
        int ldt = 0;
        double work[1] = {7.0};
        int lwork = 1;
        int info = -1;

        dgeqfb_(&m, &n, a, &lda, t, &ldt, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgeqfb_ zero-k info");
        ASSERT_EQ_DBL(5.0, a[0], 0.0, "dgeqfb_ zero-k preserves a");
        ASSERT_EQ_DBL(6.0, t[0], 0.0, "dgeqfb_ zero-k preserves t");
        ASSERT_EQ_DBL(7.0, work[0], 0.0, "dgeqfb_ zero-k preserves work");
    }

    TEST_CASE("small inputs match dgeqr2 delegation path");
    {
        int m = 2;
        int n = 2;
        double a_geqfb[4] = {1.0, 3.0, 2.0, 4.0};
        double a_geqr2[4] = {1.0, 3.0, 2.0, 4.0};
        int lda = 2;
        double t_geqfb[2] = {0.0, 0.0};
        double t_geqr2[2] = {0.0, 0.0};
        int ldt = 2;
        double work_geqfb[4] = {0.0, 0.0, 0.0, 0.0};
        double work_geqr2[4] = {0.0, 0.0, 0.0, 0.0};
        int lwork = 4;
        int info_geqfb = -1;
        int info_geqr2 = -1;

        dgeqfb_(&m, &n, a_geqfb, &lda, t_geqfb, &ldt, work_geqfb, &lwork, &info_geqfb);
        dgeqr2_(&m, &n, a_geqr2, &lda, t_geqr2, work_geqr2, &info_geqr2);

        ASSERT_EQ_INT(0, info_geqfb, "dgeqfb_ small info");
        ASSERT_EQ_INT(info_geqr2, info_geqfb, "dgeqfb_ matches dgeqr2 info");
        ASSERT_EQ_DBL(a_geqr2[0], a_geqfb[0], 1e-12, "dgeqfb_ matches dgeqr2 a[0]");
        ASSERT_EQ_DBL(a_geqr2[1], a_geqfb[1], 1e-12, "dgeqfb_ matches dgeqr2 a[1]");
        ASSERT_EQ_DBL(a_geqr2[2], a_geqfb[2], 1e-12, "dgeqfb_ matches dgeqr2 a[2]");
        ASSERT_EQ_DBL(a_geqr2[3], a_geqfb[3], 1e-12, "dgeqfb_ matches dgeqr2 a[3]");
        ASSERT_EQ_DBL(t_geqr2[0], t_geqfb[0], 1e-12, "dgeqfb_ matches dgeqr2 tau[0]");
        ASSERT_EQ_DBL(t_geqr2[1], t_geqfb[1], 1e-12, "dgeqfb_ matches dgeqr2 tau[1]");
    }
}

int main(void) {
    srand(42);
    test_dgeqfb_basic();
    print_test_summary("dgeqfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
