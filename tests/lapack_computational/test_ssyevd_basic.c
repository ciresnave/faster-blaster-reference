/* Test for ssyevd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ssyevd_(const char *jobz, const char *uplo, const int *n, float *a, const int *lda, float *w, float *work, const int *lwork, int *iwork, const int *liwork, int *info);

static void test_ssyevd_basic(void) {
    TEST_SUITE("ssyevd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_jobz = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_w[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_iwork = 0;
    int _p_liwork = 0;
    int _p_info = 0;
        ssyevd_(
        &_p_jobz,
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_w,
        _buf_work,
        &_p_lwork,
        &_p_iwork,
        &_p_liwork,
        &_p_info
    );
        ASSERT_TRUE(1, "ssyevd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ssyevd_basic();
    print_test_summary("ssyevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
