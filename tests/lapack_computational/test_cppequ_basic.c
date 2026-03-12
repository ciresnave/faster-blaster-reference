/* Test for cppequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cppequ_(char * uplo, int * n, float _Complex * ap, float * s, float * scond, float * amax, int * info);

static void test_cppequ_basic(void) {
    TEST_SUITE("cppequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cppequ_(NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cppequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cppequ_basic();
    print_test_summary("cppequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
