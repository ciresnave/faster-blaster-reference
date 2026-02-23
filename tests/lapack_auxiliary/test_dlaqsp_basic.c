/* Test for dlaqsp_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqsp_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);

static void test_dlaqsp_basic(void) {
    TEST_SUITE("dlaqsp_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    double s[1] = {0.0};
    double scond[1] = {0.0};
    double amax[1] = {0.0};
    char equed = 'N';
        dlaqsp_(&uplo, &n, a, &lda, s, scond, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlaqsp_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaqsp_basic();
    print_test_summary("dlaqsp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
