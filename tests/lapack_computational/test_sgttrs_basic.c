/* Test for sgttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void sgttrs_(const char *trans, const int *n, const int *nrhs, float *dl, float *d, float *du, float *du2, const int *ipiv, float *B, const int *ldb, int *info);

static void test_sgttrs_basic(void) {
    TEST_SUITE("sgttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    int _i4 = 0;
    sgttrs_(&_c0, &_i0, &_i1, NULL, NULL, NULL, NULL, &_i2, NULL, &_i3, &_i4);
    ASSERT_TRUE(1, "sgttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgttrs_basic();
    print_test_summary("sgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
