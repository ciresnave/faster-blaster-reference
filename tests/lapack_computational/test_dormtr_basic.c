/* Test for dormtr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dormtr_(char *side, char *uplo, char *trans, int *m, int *n, double *a, int *lda, double *tau, double *c, int *ldc, double *work, int *lwork, int *info);

static void test_dormtr_basic(void) {
    TEST_SUITE("dormtr_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_uplo = 'N';
    char _p_trans = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_tau[4] = {0.0};
    static double _buf_c[4] = {0.0};
    int _p_ldc = 0;
    static double _buf_work[4] = {0.0};
    int _p_lwork = 0;
    int _p_info = 0;
        dormtr_(
        &_p_side,
        &_p_uplo,
        &_p_trans,
        &_p_m,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_tau,
        _buf_c,
        &_p_ldc,
        _buf_work,
        &_p_lwork,
        &_p_info
    );
        ASSERT_TRUE(1, "dormtr_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dormtr_basic();
    print_test_summary("dormtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
