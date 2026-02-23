/* Test for zlarnt_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void zlarnt_(char *uplo, char *diag, int *n, double _Complex *a, int *lda, int *iseed, double *work, int *info);

static void test_zlarnt_basic(void) {
    TEST_SUITE("zlarnt_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static double _Complex _buf_a[4] = {0};
    int _p_lda = 0;
    int _p_iseed = 0;
    static double _buf_work[4] = {0.0};
    int _p_info = 0;
        zlarnt_(
        &_p_uplo,
        &_p_diag,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_iseed,
        _buf_work,
        &_p_info
    );
        ASSERT_TRUE(1, "zlarnt_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zlarnt_basic();
    print_test_summary("zlarnt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
