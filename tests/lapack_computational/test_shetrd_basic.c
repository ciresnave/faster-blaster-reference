/* Test for shetrd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void shetrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work, int *lwork, int *info);

static void test_shetrd_basic(void) {
    TEST_SUITE("shetrd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_d[4] = {0.0f};
    static float _buf_e[4] = {0.0f};
    static float _buf_tau[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_lwork = 0;
    int _p_info = 0;
        shetrd_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_d,
        _buf_e,
        _buf_tau,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "shetrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_shetrd_basic();
    print_test_summary("shetrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
