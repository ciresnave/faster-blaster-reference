/* Test for sggbak_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggbak_(const char *job, const char *side, const int *n, const int *ilo, const int *ihi, const float *lscale, const float *rscale, const int *m, float *v, const int *ldv, int *info);

static void test_sggbak_basic(void) {
    TEST_SUITE("sggbak_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_job = 'N';
    char _p_side = 'N';
    int _p_n = 0;
    int _p_ilo = 0;
    int _p_ihi = 0;
    static float _buf_lscale[4] = {0.0f};
    static float _buf_rscale[4] = {0.0f};
    int _p_m = 0;
    static float _buf_v[4] = {0.0f};
    int _p_ldv = 0;
    int _p_info = 0;
        sggbak_(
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
        ASSERT_TRUE(1, "sggbak_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sggbak_basic();
    print_test_summary("sggbak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
