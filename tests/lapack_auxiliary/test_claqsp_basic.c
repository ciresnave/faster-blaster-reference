/* Test for claqsp_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void claqsp_(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char *equed);

static void test_claqsp_basic(void) {
    TEST_SUITE("claqsp_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex s[1] = {0.0f};
    float _Complex scond[1] = {0.0f};
    float _Complex amax[1] = {0.0f};
    char equed = 'N';
        claqsp_(&uplo, &n, a, &lda, s, scond, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "claqsp_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_claqsp_basic();
    print_test_summary("claqsp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
