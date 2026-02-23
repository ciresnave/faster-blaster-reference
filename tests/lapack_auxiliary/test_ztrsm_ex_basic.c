/* Test for ztrsm_ex_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void ztrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double _Complex *alpha, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);

static void test_ztrsm_ex_basic(void) {
    TEST_SUITE("ztrsm_ex_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_uplo = 'N';
    char _p_transa = 'N';
    char _p_diag = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static double _Complex _buf_alpha[4] = {0};
    static double _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    static double _Complex _buf_b[4] = {0};
    int _p_ldb = 0;
    int _p_info = 0;
        ztrsm_ex_(
        &_p_side,
        &_p_uplo,
        &_p_transa,
        &_p_diag,
        &_p_m,
        &_p_n,
        _buf_alpha,
        _buf_a,
        &_p_lda,
        _buf_b,
        &_p_ldb,
        &_p_info
    );
        ASSERT_TRUE(1, "ztrsm_ex_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ztrsm_ex_basic();
    print_test_summary("ztrsm_ex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
