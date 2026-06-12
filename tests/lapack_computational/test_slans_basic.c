/* Test for slans_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slans_(const char *norm, const char *uplo, int *n, float *a, int *lda, float *work, float *result);

static void test_slans_basic(void) {
    TEST_SUITE("slans_ basic");

    TEST_CASE("n=0 returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        int lda = 3;
        float a[3] = {1.0F, -2.0F, 7.0F};
        float work[2] = {12.0F, 13.0F};
        float result = -1.0F;

        slans_(&norm, &uplo, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 0.0F, 0.0F, "slans_ zero-size norm");
        ASSERT_EQ_FLT(work[0], 12.0F, 0.0F, "slans_ preserves work[0]");
        ASSERT_EQ_FLT(work[1], 13.0F, 0.0F, "slans_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the full stored square block");
    {
        char norm = 'F';
        char uplo = 'U';
        int n = 2;
        int lda = 3;
        float a[6] = {1.0F, -2.0F, 91.0F, 3.0F, 4.0F, 92.0F};
        float work[2] = {21.0F, 22.0F};
        float result = -1.0F;

        slans_(&norm, &uplo, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 5.47722558F, 1.0E-5F, "slans_ Frobenius norm over active square entries");
        ASSERT_EQ_FLT(work[0], 21.0F, 0.0F, "slans_ Frobenius path preserves work[0]");
        ASSERT_EQ_FLT(work[1], 22.0F, 0.0F, "slans_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute active entry");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 2;
        int lda = 3;
        float a[6] = {-1.0F, 2.0F, 51.0F, 3.0F, -4.0F, 52.0F};
        float work[1] = {31.0F};
        float result = -1.0F;

        slans_(&norm, &uplo, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 4.0F, 0.0F, "slans_ maximum absolute active entry");
        ASSERT_EQ_FLT(work[0], 31.0F, 0.0F, "slans_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_slans_basic();
    print_test_summary("slans_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
