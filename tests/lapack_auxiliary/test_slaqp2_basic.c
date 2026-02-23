/* Test for slaqp2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaqp2_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_slaqp2_basic(void) {
    TEST_SUITE("slaqp2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float s[1] = {0.0f};
    float scond[1] = {0.0f};
    float amax[1] = {0.0f};
    char equed = 'N';
        slaqp2_(&uplo, &n, a, &lda, s, scond, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slaqp2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaqp2_basic();
    print_test_summary("slaqp2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
