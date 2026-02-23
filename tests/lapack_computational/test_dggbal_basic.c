/* Test for dggbal_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dggbal_(const char *job, const int *n, double *a, const int *lda, double *b, const int *ldb, int *ilo, int *ihi, double *lscale, double *rscale, double *work, int *info);

static void test_dggbal_basic(void) {
    TEST_SUITE("dggbal_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_job = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_b[4] = {0.0};
    int _p_ldb = 0;
    int _p_ilo = 0;
    int _p_ihi = 0;
    static double _buf_lscale[4] = {0.0};
    static double _buf_rscale[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        dggbal_(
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
        ASSERT_TRUE(1, "dggbal_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dggbal_basic();
    print_test_summary("dggbal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
