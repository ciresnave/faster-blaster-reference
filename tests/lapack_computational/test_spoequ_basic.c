/* Test for spoequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spoequ_(const int *n, const float *A, const int *lda, float *s, float *scond, float *amax, int *info);

static void test_spoequ_basic(void) {
    TEST_SUITE("spoequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float A[1] = {0.0f};
    int lda = 1;
    float s[1] = {0.0f};
    float scond[1] = {0.0f};
    float amax[1] = {0.0f};
    int info = 0;
        spoequ_(&n, A, &lda, s, scond, amax, &info);
    ASSERT_TRUE(info == 0, "spoequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spoequ_basic();
    print_test_summary("spoequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
