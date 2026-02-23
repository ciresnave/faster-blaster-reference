/* Test for sggglm_ */
/* Generalized linear model (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void sggglm_(int* n, int* m, int* p, float* a, int* lda, float* b, int* ldb, float* d, float* x, float* y, float* work, int* lwork, int* info);

static void test_sggglm_basic(void) {
    TEST_SUITE("sggglm_ basic");
    TEST_CASE("Basic callability test");
    {
    int n = 1;
    int m = 1;
    int p = 1;
    float a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
    float d[1] = {0.0f};
    float x[1] = {0.0f};
    float y[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;

        sggglm_(&n, &m, &p, a, &lda, b, &ldb, d, x, y, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "sggglm_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_sggglm_basic();
    print_test_summary("sggglm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
