/* Test for dpoequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpoequ_(const int *n, const double *A, const int *lda, double *s, double *scond, double *amax, int *info);

static void test_dpoequ_basic(void) {
    TEST_SUITE("dpoequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    double s[1] = {0.0};
    double scond[1] = {0.0};
    double amax[1] = {0.0};
    int info = 0;
        dpoequ_(&n, A, &lda, s, scond, amax, &info);
    ASSERT_TRUE(info == 0, "dpoequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpoequ_basic();
    print_test_summary("dpoequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
