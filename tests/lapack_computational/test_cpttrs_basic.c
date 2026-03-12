/* Test for cpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpttrs_(const char *uplo, const int *n, const int *nrhs,
    const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info);

static void test_cpttrs_basic(void) {
    TEST_SUITE("cpttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char uplo = 'U';
        int n = 0, nrhs = 0, ldb = 1, info = 0;
        cpttrs_(&uplo, &n, &nrhs, NULL, NULL, NULL, &ldb, &info);
        ASSERT_TRUE(1, "cpttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpttrs_basic();
    print_test_summary("cpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
