/* Test for slatrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slatrd_(char *uplo, int *n, int *nb, float *a, int *lda, float *e, float *tau, float *w, int *ldw);

static void test_slatrd_basic(void) {
    TEST_SUITE("slatrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nb = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float e[1] = {0.0f};
    float tau[1] = {0.0f};
    float w[1] = {0.0f};
    int ldw = 0;
        slatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slatrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slatrd_basic();
    print_test_summary("slatrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
