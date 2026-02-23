/* Test for slatem_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slatem_(char *uplo, int *n, float *a, int *lda, int *iseed, float *work);

static void test_slatem_basic(void) {
    TEST_SUITE("slatem_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
    char _p_uplo = 'N';
    int _p_n = 0;
    static float _buf_a[4] = {0.0f};
    int _p_lda = 0;
    int _p_iseed = 0;
    static float _buf_work[4] = {0.0f};
        slatem_(
        &_p_uplo,
        &_p_n,
        _buf_a,
        &_p_lda,
        &_p_iseed,
        _buf_work
    );
        ASSERT_TRUE(1, "slatem_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slatem_basic();
    print_test_summary("slatem_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
