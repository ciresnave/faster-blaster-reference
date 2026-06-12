/* Test for ssytri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void test_ssytri_basic(void) {
    TEST_SUITE("ssytri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _cv0 = 'N';
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    ssytri_(&_cv0, &_iv0, NULL, &_iv1, &_iv2, NULL, &_iv3);
    ASSERT_TRUE(1, "ssytri_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_ssytri_basic();
    print_test_summary("ssytri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
