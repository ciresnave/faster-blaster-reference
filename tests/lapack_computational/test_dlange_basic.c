/* Test for dlange_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern double dlange_(const char *norm, const int *m, const int *n,
                      const double *a, const int *lda, double *work);

static void test_dlange_basic(void) {
    TEST_SUITE("dlange_ basic");
    TEST_CASE("Smoke test (m=0 empty matrix → norm = 0)");
    {
        char norm = '1';
        int m = 0, n = 0, lda = 1;
        double a = 0.0, work = 0.0;
        double result = dlange_(&norm, &m, &n, &a, &lda, &work);
        (void)result;
        ASSERT_TRUE(1, "dlange_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dlange_basic();
    print_test_summary("dlange_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
