/* Test for dlaqsy2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaqsy2_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);

static void test_dlaqsy2_basic(void) {
    TEST_SUITE("dlaqsy2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    static double _buf_s[4] = {0.0};
    static double _buf_scond[4] = {0.0};
    static double _buf_amax[4] = {0.0};
    char _p_equed = 'N';
        dlaqsy2_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        _buf_s,
        _buf_scond,
        _buf_amax,
        &_p_equed
    );
        ASSERT_TRUE(1, "dlaqsy2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlaqsy2_basic();
    print_test_summary("dlaqsy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
