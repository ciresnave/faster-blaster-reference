/* Test for spocon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spocon_(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);

static void test_spocon_basic(void) {
    TEST_SUITE("spocon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'L';
    int n = 0;
    float a[1] = {0};
    int lda = 1;
    float anorm[1] = {0};
    float rcond[1] = {0};
    float work[1] = {0};
    int iwork[1] = {0};
    int info = 0;

    spocon_(&uplo, &n, a, &lda, anorm, rcond, work, iwork, &info);
    ASSERT_TRUE(info == 0, "spocon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spocon_basic();
    print_test_summary("spocon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
