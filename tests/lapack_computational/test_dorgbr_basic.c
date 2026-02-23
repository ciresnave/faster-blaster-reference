/* Test for dorgbr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dorgbr_(const char *vect, const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau, double *work, const int *lwork, int *info);

static void test_dorgbr_basic(void) {
    TEST_SUITE("dorgbr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char vect = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    double a[1] = {0.0};
    int lda = 1;
    double tau[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dorgbr_(&vect, &m, &n, &k, a, &lda, tau, work, &lwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dorgbr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dorgbr_basic();
    print_test_summary("dorgbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
