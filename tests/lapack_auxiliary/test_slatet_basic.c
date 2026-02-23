/* Test for slatet_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slatet_(char *uplo, int *n, float *a, int *lda);

static void test_slatet_basic(void) {
    TEST_SUITE("slatet_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
        slatet_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "slatet_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slatet_basic();
    print_test_summary("slatet_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
