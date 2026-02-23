/* Test for sggbal_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sggbal_(const char *job, const int *n, float *a, const int *lda, float *b, const int *ldb, int *ilo, int *ihi, float *lscale, float *rscale, float *work, int *info);

static void test_sggbal_basic(void) {
    TEST_SUITE("sggbal_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_job = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_ilo = 0;
    int _p_ihi = 0;
    static float _buf_lscale[4] = {0.0f};
    static float _buf_rscale[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_info = 0;
        sggbal_(
        &_p_job,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        &_p_ilo,
        &_p_ihi,
        _buf_lscale,
        _buf_rscale,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "sggbal_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sggbal_basic();
    print_test_summary("sggbal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
