/* Deterministic edge-case tests for zggbak_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zggbak_basic(void) {
    TEST_SUITE("zggbak_ basic");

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
        double _Complex v[1] = {0.0};

        zggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(info, -1, "zggbak_ rejects invalid job");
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
        double _Complex v[1] = {0.0};

        zggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -2, "zggbak_ rejects invalid side");

        side = 'R';
        n = -1;
        info = 0;
        zggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -3, "zggbak_ rejects negative n");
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
        double _Complex v[1] = {0.0};

        zggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -9, "zggbak_ rejects ldv < n");

        n = 0;
        ldv = 1;
        info = -1;
        zggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, 0, "zggbak_ accepts n=0");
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
        double _Complex v[1] = {2.5 - (0.5 * _Complex_I)};

        zggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(info, 0, "zggbak_ accepts 1x1 input");
        ASSERT_EQ_DBL(creal(v[0]), 2.5, 1.0e-12, "zggbak_ leaves vector real part unchanged for job=N");
        ASSERT_EQ_DBL(cimag(v[0]), -0.5, 1.0e-12, "zggbak_ leaves vector imaginary part unchanged for job=N");
    }
}

int main(void) {
    test_zggbak_basic();
    print_test_summary("zggbak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
