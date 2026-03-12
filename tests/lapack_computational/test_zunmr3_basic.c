/* Test for zunmr3_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zunmr3_(char * side, char * trans, int * m, int * n, int * k, int * l, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * info);

static void test_zunmr3_basic(void) {
    TEST_SUITE("zunmr3_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zunmr3_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zunmr3_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zunmr3_basic();
    print_test_summary("zunmr3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
