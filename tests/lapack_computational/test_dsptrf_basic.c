/* Test for dsptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void test_dsptrf_basic(void) {
    TEST_SUITE("dsptrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char uplo = 'U';
        int n = 0;
        double ap[1] = {0.0};
        int ipiv[1] = {0};
        int info = -1;
        dsptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "dsptrf_ quick-return info");
    }
}

int main(void) {
    srand(42);
    test_dsptrf_basic();
    print_test_summary("dsptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
