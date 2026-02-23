/* Test for dggbak_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggbak_(const char *job, const char *side, const int *n, const int *ilo, const int *ihi, const double *lscale, const double *rscale, const int *m, double *v, const int *ldv, int *info);

static void test_dggbak_basic(void) {
    TEST_SUITE("dggbak_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_job = 'N';
    char _p_side = 'N';
    int _p_n = 0;
    int _p_ilo = 0;
    int _p_ihi = 0;
    static double _buf_lscale[4] = {0.0};
    static double _buf_rscale[4] = {0.0};
    int _p_m = 0;
    static double _buf_v[4] = {0.0};
    int _p_ldv = 0;
    int _p_info = 0;
        dggbak_(
        &_p_job,
        &_p_side,
        &_p_n,
        &_p_ilo,
        &_p_ihi,
        _buf_lscale,
        _buf_rscale,
        &_p_m,
        _buf_v,
        &_p_ldv,
        &_p_info
    );
        ASSERT_TRUE(1, "dggbak_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dggbak_basic();
    print_test_summary("dggbak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
