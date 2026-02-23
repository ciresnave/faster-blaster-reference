/* Test for ssptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssptri_(const char *uplo, const int *n, float *ap, const int *ipiv, float *work, int *info);

static void test_ssptri_basic(void) {
    TEST_SUITE("ssptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    float ap[1] = {0.0f};
    int ipiv = 0;
    float work[1] = {0.0f};
    int info = 0;
        ssptri_(&uplo, &n, ap, &ipiv, work, &info);
    ASSERT_TRUE(info == 0, "ssptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssptri_basic();
    print_test_summary("ssptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
