/* Test for ssptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void test_ssptrf_basic(void) {
    TEST_SUITE("ssptrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char uplo = 'U';
        int n = 0;
        float ap[1] = {0.0f};
        int ipiv[1] = {0};
        int info = -1;
        ssptrf_(&uplo, &n, ap, ipiv, &info);
        ASSERT_EQ_INT(0, info, "ssptrf_ quick-return info");
    }
}

int main(void) {
    srand(42);
    test_ssptrf_basic();
    print_test_summary("ssptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
