/* Test for ztptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztptri_(const char *uplo, const char *diag, const int *n, double _Complex *ap, int *info);

static void test_ztptri_basic(void) {
    TEST_SUITE("ztptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int info = 0;
        ztptri_(&uplo, &diag, &n, NULL, &info);
    ASSERT_EQ_INT(info, 0, "ztptri_ n=0 info");
    }
}

int main(void) {
    srand(42);
    test_ztptri_basic();
    print_test_summary("ztptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
