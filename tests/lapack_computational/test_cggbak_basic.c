/* Deterministic edge-case tests for cggbak_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cggbak_basic(void) {
    TEST_SUITE("cggbak_ basic");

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
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float _Complex v[1] = {0.0F + (0.0F * _Complex_I)};

        cggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(info, -1, "cggbak_ rejects invalid job");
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
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float _Complex v[1] = {0.0F + (0.0F * _Complex_I)};

        cggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -2, "cggbak_ rejects invalid side");

        side = 'R';
        n = -1;
        info = 0;
        cggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -3, "cggbak_ rejects negative n");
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
        float lscale[1] = {0.0F};
        float rscale[1] = {0.0F};
        float _Complex v[1] = {0.0F + (0.0F * _Complex_I)};

        cggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, -9, "cggbak_ rejects ldv < n");

        n = 0;
        ldv = 1;
        info = -1;
        cggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);
        ASSERT_EQ_INT(info, 0, "cggbak_ accepts n=0");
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
        float lscale[1] = {1.0F};
        float rscale[1] = {1.0F};
        float _Complex v[1] = {2.5F - (0.5F * _Complex_I)};

        cggbak_(&job, &side, &n, &ilo, &ihi, lscale, rscale, &m, v, &ldv, &info);

        ASSERT_EQ_INT(info, 0, "cggbak_ accepts 1x1 input");
        ASSERT_EQ_FLT(crealf(v[0]), 2.5F, 1.0e-6F, "cggbak_ leaves vector real part unchanged for job=N");
        ASSERT_EQ_FLT(cimagf(v[0]), -0.5F, 1.0e-6F, "cggbak_ leaves vector imaginary part unchanged for job=N");
    }
}

int main(void) {
    test_cggbak_basic();
    print_test_summary("cggbak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
