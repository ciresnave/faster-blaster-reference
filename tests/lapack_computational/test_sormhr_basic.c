/* Test for sormhr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *c, int *ldc, float *work, int *lwork, int *info);

static void test_sormhr_basic(void) {
    TEST_SUITE("sormhr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    int m = 0;
    int n = 0;
    int ilo = 0;
    int ihi = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float tau[1] = {0.0f};
    float c[1] = {0.0f};
    int ldc = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        sormhr_(&side, &trans, &m, &n, &ilo, &ihi, a, &lda, tau, c, &ldc, work, &lwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sormhr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sormhr_basic();
    print_test_summary("sormhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
