/* Test for zlaqsb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlaqsb_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char *equed);

static void test_zlaqsb_basic(void) {
    TEST_SUITE("zlaqsb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex s[1] = {0.0};
    double _Complex scond[1] = {0.0};
    double _Complex amax[1] = {0.0};
    char equed = 'N';
        zlaqsb_(&uplo, &n, a, &lda, s, scond, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlaqsb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlaqsb_basic();
    print_test_summary("zlaqsb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
