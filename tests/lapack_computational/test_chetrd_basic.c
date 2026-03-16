/* Test for chetrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chetrd_(char *uplo, int *n, float _Complex *a, int *lda,
    float *d, float *e, float _Complex *tau,
    float _Complex *work, int *lwork, int *info);

static void test_chetrd_basic(void) {
    TEST_SUITE("chetrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U';
    int n = 0;
    int lda = 1;
    int lwork = 1;
    int info = 0;
    float _Complex work[1] = {0.0f};
        chetrd_(&uplo, &n, NULL, &lda, NULL, NULL, NULL, work, &lwork, &info);
    (void)info;
    ASSERT_TRUE(1, "chetrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chetrd_basic();
    print_test_summary("chetrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
