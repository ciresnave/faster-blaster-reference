/* Test for zlaset_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void zlaset_(char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta, double _Complex *a, int *lda);

static void test_zlaset_basic(void) {
    TEST_SUITE("zlaset_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    zlaset_(&_c0, &_i0, &_i1, NULL, NULL, NULL, &_i2);
    ASSERT_TRUE(1, "zlaset_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlaset_basic();
    print_test_summary("zlaset_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
