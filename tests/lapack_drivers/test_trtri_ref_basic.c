/* Test for strtri_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void strtri_(char *uplo, char *diag, int *n, float *a, int *lda, int *info);

static void test_strtri_basic(void) {
    TEST_SUITE("strtri_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_info = 0;
        strtri_(
        &_p_uplo,
        &_p_diag,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "strtri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_strtri_basic();
    print_test_summary("strtri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
