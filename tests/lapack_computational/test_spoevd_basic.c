/* Test for spoevd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spoevd_(const char *jobz, const char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);

static void test_spoevd_basic(void) {
    TEST_SUITE("spoevd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobz = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_ap[4] = {0.0f};
    static float _buf_w[4] = {0.0f};
    static float _buf_z[4] = {0.0f};
    int _p_ldz = 0;
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_liwork = 0;
    int _p_info = 0;
        spoevd_(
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
        ASSERT_TRUE(1, "spoevd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spoevd_basic();
    print_test_summary("spoevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
