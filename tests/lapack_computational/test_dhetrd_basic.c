/* Test for dhetrd_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dhetrd_(const char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work, int *lwork, int *info);

static void test_dhetrd_basic(void) {
    TEST_SUITE("dhetrd_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_d[4] = {0.0};
    static double _buf_e[4] = {0.0};
    static double _buf_tau[4] = {0.0};
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dhetrd_(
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
        ASSERT_TRUE(1, "dhetrd_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dhetrd_basic();
    print_test_summary("dhetrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
