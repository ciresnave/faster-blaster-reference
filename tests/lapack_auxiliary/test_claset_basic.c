/* Test for claset_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>
extern void claset_(char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta, float _Complex *a, int *lda);

static void test_claset_basic(void) {
    TEST_SUITE("claset_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char _c0 = 'N';
    int _i0 = 0;
    int _i1 = 0;
    int _i2 = 0;
    claset_(&_c0, &_i0, &_i1, NULL, NULL, NULL, &_i2);
    ASSERT_TRUE(1, "claset_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_claset_basic();
    print_test_summary("claset_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
