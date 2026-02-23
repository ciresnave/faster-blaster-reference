/* Test for dgglse_ */
/* Generalized linear equality-constrained least squares (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dgglse_(int* m, int* n, int* p, double* a, int* lda, double* b, int* ldb, double* c, double* d, double* x, double* work, int* lwork, int* info);

static void test_dgglse_basic(void) {
    TEST_SUITE("dgglse_ basic");
    TEST_CASE("Basic callability test");
    {
    int m = 1;
    int n = 1;
    int p = 1;
    double a[1] = {0.0};
    int lda = 1;
    double b[1] = {0.0};
    int ldb = 1;
    double c[1] = {0.0};
    double d[1] = {0.0};
    double x[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;

        dgglse_(&m, &n, &p, a, &lda, b, &ldb, c, d, x, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dgglse_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dgglse_basic();
    print_test_summary("dgglse_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
