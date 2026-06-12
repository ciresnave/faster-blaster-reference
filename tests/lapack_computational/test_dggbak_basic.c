/* Deterministic edge-case tests for dggbak_. */
#include "../test_common.h"
#include <stdlib.h>

extern void dggbak_(const char *job, const char *side, const int *n, const int *ilo, const int *ihi, const double *lscale, const double *rscale, const int *m, double *v, const int *ldv, int *info);

static void test_dggbak_basic(void) {
    TEST_SUITE("dggbak_ basic");

    TEST_CASE("Rejects invalid job");
    {
        char job = 'X';
        char side = 'R';
        int n = 0;
        int ilo = 0;
        int ihi = 0;
        int m = 0;
        int ldv = 1;
        int info = 0;
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double v[1] = {0.0};

        dggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(info, -1, "dggbak_ rejects invalid job");
    }

    TEST_CASE("Rejects invalid side and negative n");
    {
        char job = 'N';
        char side = 'X';
        int n = 0;
        int ilo = 0;
        int ihi = 0;
        int m = 0;
        int ldv = 1;
        int info = 0;
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double v[1] = {0.0};

        dggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -2, "dggbak_ rejects invalid side");

        side = 'R';
        n = -1;
        info = 0;
        dggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -3, "dggbak_ rejects negative n");
    }

    TEST_CASE("Rejects invalid ldv and accepts n=0 quick-return");
    {
        char job = 'N';
        char side = 'R';
        int n = 1;
        int ilo = 0;
        int ihi = 0;
        int m = 0;
        int ldv = 0;
        int info = 0;
        double lscale[1] = {0.0};
        double rscale[1] = {0.0};
        double v[1] = {0.0};

        dggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -9, "dggbak_ rejects ldv < n");

        n = 0;
        ldv = 1;
        info = -1;
        dggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, 0, "dggbak_ accepts n=0");
    }

    TEST_CASE("1x1 no-op leaves vector unchanged");
    {
        char job = 'N';
        char side = 'R';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int m = 1;
        int ldv = 1;
        int info = -1;
        double lscale[1] = {1.0};
        double rscale[1] = {1.0};
        double v[1] = {2.5};

        dggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(info, 0, "dggbak_ accepts 1x1 input");
        ASSERT_EQ_DBL(v[0], 2.5, 1.0e-12, "dggbak_ leaves vectors unchanged for job=N");
    }
}

int main(void) {
    srand(42);
    test_dggbak_basic();
    print_test_summary("dggbak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
