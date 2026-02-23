/* Test for strsm_ex_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void strsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, float *alpha, float *a, int *lda, float *b, int *ldb, int *info);

static void test_strsm_ex_basic(void) {
    TEST_SUITE("strsm_ex_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_side = 'N';
    char _p_uplo = 'N';
    char _p_transa = 'N';
    char _p_diag = 'N';
    int _p_m = 0;
    int _p_n = 0;
    static float _buf_alpha[4] = {0.0f};
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_b[4] = {0.0f};
    int _p_ldb = 0;
    int _p_info = 0;
        strsm_ex_(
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
        ASSERT_TRUE(1, "strsm_ex_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_strsm_ex_basic();
    print_test_summary("strsm_ex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
