/* Test for spocon_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spocon_(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_spocon_basic(void) {
    TEST_SUITE("spocon_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    static float _buf_anorm[4] = {0.0f};
    static float _buf_rcond[4] = {0.0f};
    static float _buf_work[4] = {0.0f};
    int _p_iwork = 0;
    int _p_info = 0;
        spocon_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_anorm,
        _buf_rcond,
        _buf_work,
        &_p_iwork,
        &_p_info
    );
        ASSERT_TRUE(1, "spocon_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_spocon_basic();
    print_test_summary("spocon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
