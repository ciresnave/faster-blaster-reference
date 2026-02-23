/* Test for sgeequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgeequ_(const int *m, const int *n, const float *A, const int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);

static void test_sgeequ_basic(void) {
    TEST_SUITE("sgeequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float A[1] = {0.0f};
    int lda = 1;
    float r[1] = {0.0f};
    float c[1] = {0.0f};
    float rowcnd[1] = {0.0f};
    float colcnd[1] = {0.0f};
    float amax[1] = {0.0f};
    int info = 0;
        sgeequ_(&m, &n, A, &lda, r, c, rowcnd, colcnd, amax, &info);
    ASSERT_TRUE(info == 0, "sgeequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgeequ_basic();
    print_test_summary("sgeequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
