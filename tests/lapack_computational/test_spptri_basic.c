/* Test for spptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spptri_(const char *uplo, const int *n, float *ap, int *info);

static void test_spptri_basic(void) {
    TEST_SUITE("spptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U';
    int n = 0;
    int info = 0;
        spptri_(&uplo, &n, NULL, &info);
    ASSERT_EQ_INT(info, 0, "spptri_ n=0 info");
    }
}

int main(void) {
    srand(42);
    test_spptri_basic();
    print_test_summary("spptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
