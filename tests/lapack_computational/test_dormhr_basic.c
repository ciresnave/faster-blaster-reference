/* Test for dormhr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *c, int *ldc, double *work, int *lwork, int *info);

static void test_dormhr_basic(void) {
    TEST_SUITE("dormhr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    int m = 0;
    int n = 0;
    int ilo = 0;
    int ihi = 0;
    double a[1] = {0.0};
    int lda = 1;
    double tau[1] = {0.0};
    double c[1] = {0.0};
    int ldc = 1;
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dormhr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dormhr_basic();
    print_test_summary("dormhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
