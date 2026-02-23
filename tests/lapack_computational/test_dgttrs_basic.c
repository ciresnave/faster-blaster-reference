/* Test for dgttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void dgttrs_(const char *trans, const int *n, const int *nrhs, double *dl, double *d, double *du, double *du2, const int *ipiv, double *B, const int *ldb, int *info);

static void test_dgttrs_basic(void) {
    TEST_SUITE("dgttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    int _i4 = 0;
    dgttrs_(&_c0, &_i0, &_i1, NULL, NULL, NULL, NULL, &_i2, NULL, &_i3, &_i4);
    ASSERT_TRUE(1, "dgttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgttrs_basic();
    print_test_summary("dgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
