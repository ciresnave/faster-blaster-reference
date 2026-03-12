/* Test for zpptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpptri_(const char *uplo, const int *n, double _Complex *ap, int *info);

static void test_zpptri_basic(void) {
    TEST_SUITE("zpptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U';
    int n = 0;
    int info = 0;
        zpptri_(&uplo, &n, NULL, &info);
    ASSERT_EQ_INT(info, 0, "zpptri_ n=0 info");
    }
}

int main(void) {
    srand(42);
    test_zpptri_basic();
    print_test_summary("zpptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
