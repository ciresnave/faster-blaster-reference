/* Test for dsptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsptri_(const char *uplo, const int *n, double *ap, const int *ipiv, double *work, int *info);

static void test_dsptri_basic(void) {
    TEST_SUITE("dsptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    double ap[1] = {0.0};
    int ipiv = 0;
    double work[1] = {0.0};
    int info = 0;
        dsptri_(&uplo, &n, ap, &ipiv, work, &info);
    ASSERT_TRUE(info == 0, "dsptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsptri_basic();
    print_test_summary("dsptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
