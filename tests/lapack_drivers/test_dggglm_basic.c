/* Test for dggglm_ */
/* Generalized linear model (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dggglm_(int* n, int* m, int* p, double* a, int* lda, double* b, int* ldb, double* d, double* x, double* y, double* work, int* lwork, int* info);

static void test_dggglm_basic(void) {
    TEST_SUITE("dggglm_ basic");
    TEST_CASE("Basic callability test");
    {
    int n = 1;
    int m = 1;
    int p = 1;
    double a[1] = {0.0};
    int lda = 1;
    double b[1] = {0.0};
    int ldb = 1;
    double d[1] = {0.0};
    double x[1] = {0.0};
    double y[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;

        dggglm_(&n, &m, &p, a, &lda, b, &ldb, d, x, y, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dggglm_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dggglm_basic();
    print_test_summary("dggglm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
