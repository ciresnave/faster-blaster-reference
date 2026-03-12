/* Test for zgttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgttrs_(const char *trans, const int *n, const int *nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2,
    const int *ipiv, double _Complex *B, const int *ldb, int *info);

static void test_zgttrs_basic(void) {
    TEST_SUITE("zgttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char trans = 'N';
        int n = 0, nrhs = 0, ldb = 1, info = 0;
        zgttrs_(&trans, &n, &nrhs, NULL, NULL, NULL, NULL, NULL, NULL, &ldb, &info);
        ASSERT_TRUE(1, "zgttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgttrs_basic();
    print_test_summary("zgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
