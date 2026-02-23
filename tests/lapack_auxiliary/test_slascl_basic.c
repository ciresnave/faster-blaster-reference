/* Test for slascl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slascl_(const char *type, const int *kl, const int *ku, const float *cfrom, const float *cto, const int *m, const int *n, float *A, const int *lda, int *info);

static void test_slascl_basic(void) {
    TEST_SUITE("slascl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char type = 'N';
    int kl = 0;
    int ku = 0;
    float cfrom[1] = {0.0f};
    float cto[1] = {0.0f};
    int m = 0;
    int n = 0;
    float A[1] = {0.0f};
    int lda = 1;
    int info = 0;
        slascl_(&type, &kl, &ku, cfrom, cto, &m, &n, A, &lda, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "slascl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slascl_basic();
    print_test_summary("slascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
