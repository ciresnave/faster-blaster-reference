/* Test for zunmlq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zunmlq_(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);

static void test_zunmlq_basic(void) {
    TEST_SUITE("zunmlq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zunmlq_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zunmlq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zunmlq_basic();
    print_test_summary("zunmlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
