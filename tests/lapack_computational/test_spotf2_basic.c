/* Test for spotf2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void spotf2_(const int *m, const int *n, float *A, const int *lda, float *work, const int *lwork, int *info);

static void test_spotf2_basic(void) {
    TEST_SUITE("spotf2_ basic");

    TEST_CASE("quick return with n=0 leaves the matrix unchanged");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        int lwork = 0;
        int info = -1;
        float a[1] = {7.0F};
        float work[1] = {9.0F};

        spotf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "spotf2_ quick return succeeds");
        ASSERT_EQ_FLT(a[0], 7.0F, 0.0F, "spotf2_ quick return preserves A");
    }

    TEST_CASE("computes a lower Cholesky factorization for a 2x2 SPD matrix");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 0;
        int info = -1;
        float a[4] = {4.0F, 2.0F, 2.0F, 3.0F};
        float work[1] = {0.0F};

        spotf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "spotf2_ SPD case succeeds");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0E-6F, "spotf2_ stores L(0,0)");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0E-6F, "spotf2_ stores L(1,0)");
        ASSERT_EQ_FLT(a[2], 2.0F, 0.0F, "spotf2_ leaves upper entry untouched");
        ASSERT_EQ_FLT(a[3], 1.41421356F, 1.0E-5F, "spotf2_ stores L(1,1)");
    }

    TEST_CASE("reports the first nonpositive pivot encountered");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 0;
        int info = -1;
        float a[4] = {1.0F, 2.0F, 2.0F, 1.0F};
        float work[1] = {0.0F};

        spotf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(2, info, "spotf2_ reports the second pivot failure");
        ASSERT_EQ_FLT(a[0], 1.0F, 1.0E-6F, "spotf2_ stores the first diagonal before failing");
        ASSERT_EQ_FLT(a[1], 2.0F, 1.0E-6F, "spotf2_ updates the first column before failing");
    }
}

int main(void) {
    srand(42);
    test_spotf2_basic();
    print_test_summary("spotf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
