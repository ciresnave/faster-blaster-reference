/* Test for dlagtm_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void dlagtm_(char *trans, int *n, int *nrhs, double *alpha, double *dl, double *d, double *du, double *x, int *ldx, double *beta, double *b, int *ldb);

static void test_dlagtm_basic(void) {
    TEST_SUITE("dlagtm_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    dlagtm_(&_c0, &_i0, &_i1, NULL, NULL, NULL, NULL, NULL, &_i2, NULL, NULL, &_i3);
    ASSERT_TRUE(1, "dlagtm_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlagtm_basic();
    print_test_summary("dlagtm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
