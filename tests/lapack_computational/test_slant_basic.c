/* Test for slant_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slant_(const char *norm, const char *uplo, const char *diag, int *n, float *a, int *lda, float *work, float *result);

static void test_slant_basic(void) {
    TEST_SUITE("slant_ basic");

    TEST_CASE("n=0 returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'U';
        int n = 0;
        int lda = 3;
        float a[3] = {1.0F, -2.0F, 7.0F};
        float work[2] = {12.0F, 13.0F};
        float result = -1.0F;

        slant_(&norm, &uplo, &diag, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 0.0F, 0.0F, "slant_ zero-size norm");
        ASSERT_EQ_FLT(work[0], 12.0F, 0.0F, "slant_ preserves work[0]");
        ASSERT_EQ_FLT(work[1], 13.0F, 0.0F, "slant_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the full stored square block");
    {
        char norm = 'F';
        char uplo = 'L';
        char diag = 'N';
        int n = 2;
        int lda = 3;
        float a[6] = {1.0F, -2.0F, 91.0F, 3.0F, 4.0F, 92.0F};
        float work[2] = {21.0F, 22.0F};
        float result = -1.0F;

        slant_(&norm, &uplo, &diag, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 5.47722558F, 1.0E-5F, "slant_ Frobenius norm over active square entries");
        ASSERT_EQ_FLT(work[0], 21.0F, 0.0F, "slant_ Frobenius path preserves work[0]");
        ASSERT_EQ_FLT(work[1], 22.0F, 0.0F, "slant_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute active entry");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'U';
        int n = 2;
        int lda = 3;
        float a[6] = {-1.0F, 2.0F, 51.0F, 3.0F, -4.0F, 52.0F};
        float work[1] = {31.0F};
        float result = -1.0F;

        slant_(&norm, &uplo, &diag, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 4.0F, 0.0F, "slant_ maximum absolute active entry");
        ASSERT_EQ_FLT(work[0], 31.0F, 0.0F, "slant_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_slant_basic();
    print_test_summary("slant_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
