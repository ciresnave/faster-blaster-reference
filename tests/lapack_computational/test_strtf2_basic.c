/* Test for strtf2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void strtf2_(const char *transr, const char *uplo, const char *diag, const int *n, float *a, const int *lda, int *info);

static void test_strtf2_basic(void) {
    TEST_SUITE("strtf2_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_transr = 'N';
    char _p_uplo = 'N';
    char _p_diag = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_info = 0;
        strtf2_(
        &_p_transr,
        &_p_uplo,
        &_p_diag,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_info
    );
        ASSERT_TRUE(1, "strtf2_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_strtf2_basic();
    print_test_summary("strtf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
