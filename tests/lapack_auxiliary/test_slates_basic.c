/* Test for slates_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slates_(char *uplo, int *n, float *a, int *lda);

static void test_slates_basic(void) {
    TEST_SUITE("slates_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
        slates_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda
    );
        ASSERT_TRUE(1, "slates_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slates_basic();
    print_test_summary("slates_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
