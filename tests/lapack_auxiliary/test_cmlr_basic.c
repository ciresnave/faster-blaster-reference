/* Test for cmlr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void cmlr_(int *n, float _Complex *a, int *lda);

static void test_cmlr_basic(void) {
    TEST_SUITE("cmlr_ basic");
    TEST_CASE("generates unit-norm rows");
    {
        int n = 3;
        int lda = 3;
        float _Complex a[9] = {0};
        srand(42);
        cmlr_(&n, a, &lda);

        for (int i = 0; i < n; ++i) {
            float norm_sq = 0.0F;
            for (int j = 0; j < n; ++j) {
                float value_re = crealf(a[i + (j * lda)]);
                float value_im = cimagf(a[i + (j * lda)]);
                norm_sq += (value_re * value_re) + (value_im * value_im);
            }
            ASSERT_EQ_FLT(norm_sq, 1.0F, 1e-5F, "row has unit norm");
        }
    }
}

int main(void) {
    srand(42);
    test_cmlr_basic();
    print_test_summary("cmlr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
