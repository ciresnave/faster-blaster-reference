/* Test for slagtm_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void slagtm_(char *trans, int *n, int *nrhs, float *alpha, float *dl, float *d, float *du, float *x, int *ldx, float *beta, float *b, int *ldb);

static void test_slagtm_basic(void) {
    TEST_SUITE("slagtm_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    slagtm_(&_c0, &_i0, &_i1, NULL, NULL, NULL, NULL, NULL, &_i2, NULL, NULL, &_i3);
    ASSERT_TRUE(1, "slagtm_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slagtm_basic();
    print_test_summary("slagtm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
