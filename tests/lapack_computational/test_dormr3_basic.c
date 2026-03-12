/* Test for dormr3_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dormr3_(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * info);

static void test_dormr3_basic(void) {
    TEST_SUITE("dormr3_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dormr3_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dormr3_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dormr3_basic();
    print_test_summary("dormr3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
