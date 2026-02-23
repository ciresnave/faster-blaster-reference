/* Test for clauum_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clauum_(char *uplo, int *n, float _Complex *a, int *lda, int *info);

static void test_clauum_basic(void) {
    TEST_SUITE("clauum_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    int info = 0;
        clauum_(&uplo, &n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "clauum_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clauum_basic();
    print_test_summary("clauum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
