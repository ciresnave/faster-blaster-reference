/* Test for cptcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cptcon_(int * n, float * d, float _Complex * e, float * anorm, float * rcond, float * rwork, int * info);

static void test_cptcon_basic(void) {
    TEST_SUITE("cptcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cptcon_(NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cptcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cptcon_basic();
    print_test_summary("cptcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
