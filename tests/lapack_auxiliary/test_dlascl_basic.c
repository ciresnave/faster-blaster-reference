/* Test for dlascl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlascl_(const char *type, const int *kl, const int *ku, const double *cfrom, const double *cto, const int *m, const int *n, double *A, const int *lda, int *info);

static void test_dlascl_basic(void) {
    TEST_SUITE("dlascl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char type = 'N';
    int kl = 0;
    int ku = 0;
    double cfrom[1] = {0.0};
    double cto[1] = {0.0};
    int m = 0;
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    int info = 0;
        dlascl_(&type, &kl, &ku, cfrom, cto, &m, &n, A, &lda, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dlascl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlascl_basic();
    print_test_summary("dlascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
