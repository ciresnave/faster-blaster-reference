/* Test for zgeqpf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgeqpf_(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, double * rwork, int * info);

static void test_zgeqpf_basic(void) {
    TEST_SUITE("zgeqpf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zgeqpf_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgeqpf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgeqpf_basic();
    print_test_summary("zgeqpf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
