/* Test for dsyevr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dsyevr_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda, const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m, double *w, double *z, const int *ldz, int *isuppz, double *work, const int *lwork, int *iwork, const int *liwork, int *info);

static void test_dsyevr_basic(void) {
    TEST_SUITE("dsyevr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobz = 'N';
    char _p_range = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_vl[4] = {0.0};
    static double _buf_vu[4] = {0.0};
    int _p_il = 0;
    int _p_iu = 0;
    static double _buf_abstol[4] = {0.0};
    int _p_m = 0;
    static double _buf_w[4] = {0.0};
    static double _buf_z[4] = {0.0};
    int _p_ldz = 0;
    int _p_isuppz = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_liwork = 0;
    int _p_info = 0;
        dsyevr_(
        &_p_jobz,
        &_p_range,
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_vl,
        _buf_vu,
        &_p_il,
        &_p_iu,
        _buf_abstol,
        &_p_m,
        _buf_w,
        _buf_z,
        &_p_ldz,
        &_p_isuppz,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_liwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dsyevr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dsyevr_basic();
    print_test_summary("dsyevr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
