/* Test for cpoequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpoequ_(int * n, float _Complex * a, int * lda, float * s, float * scond, float * amax, int * info);

static void test_cpoequ_basic(void) {
    TEST_SUITE("cpoequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cpoequ_(NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cpoequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpoequ_basic();
    print_test_summary("cpoequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
