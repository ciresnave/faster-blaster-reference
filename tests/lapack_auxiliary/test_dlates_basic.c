/* Test for dlates_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlates_(char *uplo, int *n, double *a, int *lda);

static void test_dlates_basic(void) {
    TEST_SUITE("dlates_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static double _buf_a[4] = {0.0};
    int _p_lda = 0;
        dlates_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "dlates_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlates_basic();
    print_test_summary("dlates_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
