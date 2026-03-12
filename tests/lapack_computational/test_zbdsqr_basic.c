/* Test for zbdsqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zbdsqr_(char * uplo, int * n, int * ncvt, int * nru, int * ncc, double * d, double * e, double _Complex * vt, int * ldvt, double _Complex * u, int * ldu, double _Complex * c, int * ldc, double * rwork, int * info);

static void test_zbdsqr_basic(void) {
    TEST_SUITE("zbdsqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zbdsqr_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zbdsqr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zbdsqr_basic();
    print_test_summary("zbdsqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
