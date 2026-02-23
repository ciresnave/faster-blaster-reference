/* Test for claqhe_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void claqhe_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_claqhe_basic(void) {
    TEST_SUITE("claqhe_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float s[1] = {0.0f};
    float scond[1] = {0.0f};
    float amax[1] = {0.0f};
    char equed = 'N';
        claqhe_(&uplo, &n, a, &lda, s, scond, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "claqhe_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_claqhe_basic();
    print_test_summary("claqhe_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
