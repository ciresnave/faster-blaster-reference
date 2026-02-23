/* Test for dlantr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const double *A, const int *lda, double *work);

static void test_dlantr_basic(void) {
    TEST_SUITE("dlantr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char norm = 'N';
    char uplo = 'N';
    char diag = 'N';
    int m = 0;
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    double work[1] = {0.0};
        dlantr_(&norm, &uplo, &diag, &m, &n, A, &lda, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlantr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlantr_basic();
    print_test_summary("dlantr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
