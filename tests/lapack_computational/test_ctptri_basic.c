/* Test for ctptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctptri_(const char *uplo, const char *diag, const int *n, float _Complex *ap, int *info);

static void test_ctptri_basic(void) {
    TEST_SUITE("ctptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int info = 0;
        ctptri_(&uplo, &diag, &n, NULL, &info);
    ASSERT_EQ_INT(info, 0, "ctptri_ n=0 info");
    }
}

int main(void) {
    srand(42);
    test_ctptri_basic();
    print_test_summary("ctptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
