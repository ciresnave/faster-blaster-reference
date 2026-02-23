/* Test for cpptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpptrs_(const char *uplo, const int *n, const int *nrhs, const float _Complex *ap, float _Complex *b, const int *ldb, int *info);

static void test_cpptrs_basic(void) {
    TEST_SUITE("cpptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float _Complex ap[1] = {0.0f};
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "cpptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpptrs_basic();
    print_test_summary("cpptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
