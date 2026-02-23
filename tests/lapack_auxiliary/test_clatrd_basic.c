/* Test for clatrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clatrd_(char *uplo, int *n, int *nb, float _Complex *a, int *lda, float _Complex *e, float _Complex *tau, float _Complex *w, int *ldw);

static void test_clatrd_basic(void) {
    TEST_SUITE("clatrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nb = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex e[1] = {0.0f};
    float _Complex tau[1] = {0.0f};
    float _Complex w[1] = {0.0f};
    int ldw = 0;
        clatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clatrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clatrd_basic();
    print_test_summary("clatrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
