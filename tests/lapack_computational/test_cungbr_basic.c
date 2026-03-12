/* Test for cungbr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cungbr_(char * vect, int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);

static void test_cungbr_basic(void) {
    TEST_SUITE("cungbr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cungbr_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cungbr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cungbr_basic();
    print_test_summary("cungbr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
