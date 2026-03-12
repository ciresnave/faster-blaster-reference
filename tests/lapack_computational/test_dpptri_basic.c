/* Test for dpptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpptri_(const char *uplo, const int *n, double *ap, int *info);

static void test_dpptri_basic(void) {
    TEST_SUITE("dpptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U';
    int n = 0;
    int info = 0;
        dpptri_(&uplo, &n, NULL, &info);
    ASSERT_EQ_INT(info, 0, "dpptri_ n=0 info");
    }
}

int main(void) {
    srand(42);
    test_dpptri_basic();
    print_test_summary("dpptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
