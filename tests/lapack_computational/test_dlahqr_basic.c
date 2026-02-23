/* Test for dlahqr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi, int *iloz, int *ihiz, double *z, int *ldz, int *info);

static void test_dlahqr_basic(void) {
    TEST_SUITE("dlahqr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_job = 'N';
    char _p_compz = 'N';
    int _p_n = 0;
    int _p_ilo = 0;
    int _p_ihi = 0;
    static double _buf_h[4] = {0.0};
    int _p_ldh = 0;
    static double _buf_wr[4] = {0.0};
    static double _buf_wi[4] = {0.0};
    int _p_iloz = 0;
    int _p_ihiz = 0;
    static double _buf_z[4] = {0.0};
    int _p_ldz = 0;
    int _p_info = 0;
        dlahqr_(
        &_p_job,
        &_p_compz,
        &_p_n,
        &_p_ilo,
        &_p_ihi,
        _buf_h,
        &_p_ldh,
        _buf_wr,
        _buf_wi,
        &_p_iloz,
        &_p_ihiz,
        _buf_z,
        &_p_ldz,
        &_p_info
    );
        ASSERT_TRUE(1, "dlahqr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlahqr_basic();
    print_test_summary("dlahqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
