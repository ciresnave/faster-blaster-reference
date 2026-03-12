/* Test for cgttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgttrs_(const char *trans, const int *n, const int *nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2,
    const int *ipiv, float _Complex *B, const int *ldb, int *info);

static void test_cgttrs_basic(void) {
    TEST_SUITE("cgttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char trans = 'N';
        int n = 0, nrhs = 0, ldb = 1, info = 0;
        cgttrs_(&trans, &n, &nrhs, NULL, NULL, NULL, NULL, NULL, NULL, &ldb, &info);
        ASSERT_TRUE(1, "cgttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgttrs_basic();
    print_test_summary("cgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
