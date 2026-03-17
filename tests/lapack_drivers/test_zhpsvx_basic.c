/* Test for ztrsm_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztrsm_(char* side, char* uplo, char* transa, char* diag, int* m, int* n, double _Complex* alpha, double _Complex* a, int* lda, double _Complex* b, int* ldb);

static void test_ztrsm_basic(void) {
    TEST_SUITE("ztrsm_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char uplo = 'N';
    char transa = 'N';
    char diag = 'N';
    int m = 0;
    int n = 0;
    double _Complex alpha[1] = {0};
    double _Complex a[1] = {0};
    int lda = 1;
    double _Complex b[1] = {0};
    int ldb = 1;

    ztrsm_(&side, &uplo, &transa, &diag, &m, &n, alpha, a, &lda, b, &ldb);
    ASSERT_TRUE(0, "ztrsm_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztrsm_basic();
    print_test_summary("ztrsm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
