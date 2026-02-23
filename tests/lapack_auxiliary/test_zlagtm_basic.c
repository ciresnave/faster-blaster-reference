/* Test for zlagtm_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void zlagtm_(char *trans, int *n, int *nrhs, double _Complex *alpha, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *x, int *ldx, double _Complex *beta, double _Complex *b, int *ldb);

static void test_zlagtm_basic(void) {
    TEST_SUITE("zlagtm_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    zlagtm_(&_c0, &_i0, &_i1, NULL, NULL, NULL, NULL, NULL, &_i2, NULL, NULL, &_i3);
    ASSERT_TRUE(1, "zlagtm_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlagtm_basic();
    print_test_summary("zlagtm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
