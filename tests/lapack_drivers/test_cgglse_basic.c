/* Test for cgglse_ */
/* Generalized linear equality-constrained least squares (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cgglse_(int* m, int* n, int* p, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* c, float _Complex* d, float _Complex* x, float _Complex* work, int* lwork, int* info);

static void test_cgglse_basic(void) {
    TEST_SUITE("cgglse_ basic");
    TEST_CASE("Basic callability test");
    {
    int m = 1;
    int n = 1;
    int p = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex c[1] = {0.0f};
    float _Complex d[1] = {0.0f};
    float _Complex x[1] = {0.0f};
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    int info = 0;

        cgglse_(&m, &n, &p, a, &lda, b, &ldb, c, d, x, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "cgglse_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cgglse_basic();
    print_test_summary("cgglse_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
