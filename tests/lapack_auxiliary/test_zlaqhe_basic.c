/* Test for zlaqhe_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax, char *equed);

static void test_zlaqhe_basic(void) {
    TEST_SUITE("zlaqhe_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double s[1] = {0.0};
    double scond[1] = {0.0};
    double amax[1] = {0.0};
    char equed = 'N';
        zlaqhe_(&uplo, &n, a, &lda, s, scond, amax, &equed);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlaqhe_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlaqhe_basic();
    print_test_summary("zlaqhe_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
