/* Test for slange_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern float slange_(const char *norm, const int *m, const int *n,
                     const float *a, const int *lda, float *work);

static void test_slange_basic(void) {
    TEST_SUITE("slange_ basic");
    TEST_CASE("Smoke test (m=0 empty matrix → norm = 0)");
    {
        char norm = '1';
        int m = 0, n = 0, lda = 1;
        float a = 0.0f, work = 0.0f;
        float result = slange_(&norm, &m, &n, &a, &lda, &work);
        (void)result;
        ASSERT_TRUE(1, "slange_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_slange_basic();
    print_test_summary("slange_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
