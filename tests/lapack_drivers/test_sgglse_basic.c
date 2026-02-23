/* Test for sgglse_ */
/* Generalized linear equality-constrained least squares (real single) */
#include "../test_common.h"
#include <stdio.h>

extern void sgglse_(int* m, int* n, int* p, float* a, int* lda, float* b, int* ldb, float* c, float* d, float* x, float* work, int* lwork, int* info);

static void test_sgglse_basic(void) {
    TEST_SUITE("sgglse_ basic");
    TEST_CASE("Basic callability test");
    {
    int m = 1;
    int n = 1;
    int p = 1;
    float a[1] = {0.0f};
    int lda = 1;
    float b[1] = {0.0f};
    int ldb = 1;
    float c[1] = {0.0f};
    float d[1] = {0.0f};
    float x[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;

        sgglse_(&m, &n, &p, a, &lda, b, &ldb, c, d, x, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "sgglse_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_sgglse_basic();
    print_test_summary("sgglse_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
