/* Test for dlatet_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlatet_(char *uplo, int *n, double *a, int *lda);

static void test_dlatet_basic(void) {
    TEST_SUITE("dlatet_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dlatet_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dlatet_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlatet_basic();
    print_test_summary("dlatet_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
