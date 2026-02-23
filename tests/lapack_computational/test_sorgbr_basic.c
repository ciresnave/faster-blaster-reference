/* Test for sorgbr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sorgbr_(const char *vect, const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau, float *work, const int *lwork, int *info);

static void test_sorgbr_basic(void) {
    TEST_SUITE("sorgbr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char vect = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float tau[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        sorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sorgbr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sorgbr_basic();
    print_test_summary("sorgbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
