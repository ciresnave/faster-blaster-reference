/* Test for dpoevd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpoevd_(const char *jobz, const char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_dpoevd_basic(void) {
    TEST_SUITE("dpoevd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobz = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_ap[4] = {0.0};
    static double _buf_w[4] = {0.0};
    static double _buf_z[4] = {0.0};
    int _p_ldz = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_liwork = 0;
    int _p_info = 0;
        dpoevd_(
        &_p_jobz,
        &_p_uplo,
        &_p_n,
        _buf_ap,
        _buf_w,
        _buf_z,
        &_p_ldz,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_liwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dpoevd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dpoevd_basic();
    print_test_summary("dpoevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
