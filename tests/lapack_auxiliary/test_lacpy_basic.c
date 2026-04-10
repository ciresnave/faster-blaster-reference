/* Deterministic compatibility test for slacpy_ */
#include "../test_common.h"

extern void slacpy_(const char *uplo, const int *m, const int *n, const float *a, const int *lda, float *b,
                    const int *ldb);

static void test_slacpy_basic(void) {
    TEST_SUITE("slacpy_ basic");
    TEST_CASE("Copies the upper triangle without disturbing the lower triangle");
    {
        char uplo = 'U';
        int m = 3;
        int n = 3;
        int lda = 3;
        int ldb = 3;
        float a[9] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F};
        float b[9];

        for (int i = 0; i < 9; i++) {
            b[i] = -3.0F;
        }

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-6F, "diag00 copied");
        ASSERT_EQ_FLT(b[3], 4.0F, 1.0e-6F, "upper01 copied");
        ASSERT_EQ_FLT(b[6], 7.0F, 1.0e-6F, "upper02 copied");
        ASSERT_EQ_FLT(b[4], 5.0F, 1.0e-6F, "diag11 copied");
        ASSERT_EQ_FLT(b[7], 8.0F, 1.0e-6F, "upper12 copied");
        ASSERT_EQ_FLT(b[8], 9.0F, 1.0e-6F, "diag22 copied");
        ASSERT_EQ_FLT(b[1], -3.0F, 1.0e-6F, "lower10 unchanged");
        ASSERT_EQ_FLT(b[2], -3.0F, 1.0e-6F, "lower20 unchanged");
        ASSERT_EQ_FLT(b[5], -3.0F, 1.0e-6F, "lower21 unchanged");
    }
}

int main(void) {
    srand(42);
    test_slacpy_basic();
    print_test_summary("slacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
