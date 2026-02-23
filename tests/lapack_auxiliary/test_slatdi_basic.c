/* Test for slatdi_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slatdi_(char *uplo, char *trans, char *diag, int *n, float *a, int *lda, float *y, float *rcond, int *info);

static void test_slatdi_basic(void) {
    TEST_SUITE("slatdi_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_trans = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_y[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    int _p_info = 0;
        slatdi_(
        &_p_uplo,
        &_p_trans,
        &_p_diag,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_y,
        _buf_rcond,
        &_p_info
    );
        ASSERT_TRUE(1, "slatdi_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slatdi_basic();
    print_test_summary("slatdi_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
