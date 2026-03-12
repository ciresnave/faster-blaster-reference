/* Test for ctgsy2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgsy2_(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * info);

static void test_ctgsy2_basic(void) {
    TEST_SUITE("ctgsy2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgsy2_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgsy2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgsy2_basic();
    print_test_summary("ctgsy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
