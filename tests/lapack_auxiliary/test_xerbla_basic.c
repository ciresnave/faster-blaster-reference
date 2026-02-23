/* Test for xerbla_ - error handler (link-only verification, not called) */
#include "../test_common.h"
#include <stdio.h>

/* Declare but do NOT call -- xerbla_ calls abort() */
extern void xerbla_(char *srname, int *info);

static void test_xerbla_basic(void) {
    TEST_SUITE("xerbla_ basic");
    TEST_CASE("Symbol exists (link verification only)");
    {
    /* xerbla_ is purposely not called here because it terminates the process.
     * This test verifies the symbol links correctly. */
    void *ptr = (void *)xerbla_;
    ASSERT_TRUE(ptr != NULL, "xerbla_ symbol resolves correctly");
    }
}

int main(void) {
    srand(42);
    test_xerbla_basic();
    print_test_summary("xerbla_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
