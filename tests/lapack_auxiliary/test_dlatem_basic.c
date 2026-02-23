/* Test for dlatem_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlatem_(char *uplo, int *n, double *a, int *lda, int *iseed, double *work);

static void test_dlatem_basic(void) {
    TEST_SUITE("dlatem_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
    int _p_iseed = 0;
    static double _buf_work[4] = {0.0};
        dlatem_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_iseed,
        _buf_work
    );
        ASSERT_TRUE(1, "dlatem_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlatem_basic();
    print_test_summary("dlatem_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
