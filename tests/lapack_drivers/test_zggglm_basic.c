/* Test for zggglm_ */
/* Generalized linear model (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zggglm_(int* n, int* m, int* p, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* d, double _Complex* x, double _Complex* y, double _Complex* work, int* lwork, int* info);

static void test_zggglm_basic(void) {
    TEST_SUITE("zggglm_ basic");
    TEST_CASE("Basic callability test");
    {
    int n = 1;
    int m = 1;
    int p = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex d[1] = {0.0};
    double _Complex x[1] = {0.0};
    double _Complex y[1] = {0.0};
    double _Complex work[1] = {0.0};
    int lwork = 1;
    int info = 0;

        zggglm_(&n, &m, &p, a, &lda, b, &ldb, d, x, y, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "zggglm_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zggglm_basic();
    print_test_summary("zggglm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
