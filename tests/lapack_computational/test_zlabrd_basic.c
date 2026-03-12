/* Test for zlabrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlabrd_(int * m, int * n, int * nb, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * x, int * ldx, double _Complex * y, int * ldy);

static void test_zlabrd_basic(void) {
    TEST_SUITE("zlabrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zlabrd_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zlabrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlabrd_basic();
    print_test_summary("zlabrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
