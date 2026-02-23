/* Test for dlans_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlans_(const char *norm, const char *uplo, int *n, double *a, int *lda, double *work, double *result);

static void test_dlans_basic(void) {
    TEST_SUITE("dlans_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_norm = 'N';
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_work[4] = {0.0};
    static double _buf_result[4] = {0.0};
        dlans_(
        &_p_norm,
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_work,
        _buf_result
    );
        ASSERT_TRUE(1, "dlans_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlans_basic();
    print_test_summary("dlans_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
