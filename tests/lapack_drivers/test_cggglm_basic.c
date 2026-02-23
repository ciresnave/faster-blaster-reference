/* Test for cggglm_ */
/* Generalized linear model (complex single) */
#include "../test_common.h"
#include <stdio.h>

extern void cggglm_(int* n, int* m, int* p, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* d, float _Complex* x, float _Complex* y, float _Complex* work, int* lwork, int* info);

static void test_cggglm_basic(void) {
    TEST_SUITE("cggglm_ basic");
    TEST_CASE("Basic callability test");
    {
    int n = 1;
    int m = 1;
    int p = 1;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex d[1] = {0.0f};
    float _Complex x[1] = {0.0f};
    float _Complex y[1] = {0.0f};
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    int info = 0;

        cggglm_(&n, &m, &p, a, &lda, b, &ldb, d, x, y, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "cggglm_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_cggglm_basic();
    print_test_summary("cggglm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
