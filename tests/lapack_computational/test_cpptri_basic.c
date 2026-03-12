/* Test for cpptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpptri_(const char *uplo, const int *n, float _Complex *ap, int *info);

static void test_cpptri_basic(void) {
    TEST_SUITE("cpptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U';
    int n = 0;
    int info = 0;
        cpptri_(&uplo, &n, NULL, &info);
    ASSERT_EQ_INT(info, 0, "cpptri_ n=0 info");
    }
}

int main(void) {
    srand(42);
    test_cpptri_basic();
    print_test_summary("cpptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
