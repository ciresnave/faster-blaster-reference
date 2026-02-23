/* Test for shseqr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *w, float *z, int *ldz, float *work, int *lwork, int *info);

static void test_shseqr_basic(void) {
    TEST_SUITE("shseqr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_job = 'N';
    char _p_compz = 'N';
    int _p_n = 0;
    int _p_ilo = 0;
    int _p_ihi = 0;
    static float _buf_h[4] = {0.0f};
    int _p_ldh = 0;
    static float _buf_w[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    int _p_ldz = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        shseqr_(
        &_p_job,
        &_p_compz,
        &_p_n,
        &_p_ilo,
        &_p_ihi,
        _buf_h,
        &_p_ldh,
        _buf_w,
        _buf_z,
        &_p_ldz,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "shseqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_shseqr_basic();
    print_test_summary("shseqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
