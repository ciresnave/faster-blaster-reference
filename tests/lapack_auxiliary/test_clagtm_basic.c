/* Test for clagtm_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void clagtm_(char *trans, int *n, int *nrhs, float _Complex *alpha, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *x, int *ldx, float _Complex *beta, float _Complex *b, int *ldb);

static void test_clagtm_basic(void) {
    TEST_SUITE("clagtm_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    int _i3 = 0;
    clagtm_(&_c0, &_i0, &_i1, NULL, NULL, NULL, NULL, NULL, &_i2, NULL, NULL, &_i3);
    ASSERT_TRUE(1, "clagtm_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clagtm_basic();
    print_test_summary("clagtm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
