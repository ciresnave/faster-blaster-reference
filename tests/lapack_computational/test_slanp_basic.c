/* Test for slanp_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slanp_(const char *norm, const char *uplo, int *n, float *ap, float *work, float *result);

static void test_slanp_basic(void) {
    TEST_SUITE("slanp_ basic");

    TEST_CASE("n=0 returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        float ap[1] = {7.0F};
        float work[2] = {12.0F, 13.0F};
        float result = -1.0F;

        slanp_(&norm, &uplo, &n, ap, work, &result);

        ASSERT_EQ_FLT(result, 0.0F, 0.0F, "slanp_ zero-size norm");
        ASSERT_EQ_FLT(work[0], 12.0F, 0.0F, "slanp_ preserves work[0]");
        ASSERT_EQ_FLT(work[1], 13.0F, 0.0F, "slanp_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the full packed length");
    {
        char norm = 'F';
        char uplo = 'L';
        int n = 3;
        float ap[6] = {1.0F, -2.0F, 3.0F, 4.0F, -5.0F, 6.0F};
        float work[2] = {21.0F, 22.0F};
        float result = -1.0F;

        slanp_(&norm, &uplo, &n, ap, work, &result);

        ASSERT_EQ_FLT(result, 9.53939201F, 1.0E-5F, "slanp_ Frobenius norm over packed entries");
        ASSERT_EQ_FLT(work[0], 21.0F, 0.0F, "slanp_ Frobenius path preserves work[0]");
        ASSERT_EQ_FLT(work[1], 22.0F, 0.0F, "slanp_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute packed entry");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 3;
        float ap[6] = {-1.0F, 2.0F, -3.0F, 4.0F, -5.0F, 6.0F};
        float work[1] = {31.0F};
        float result = -1.0F;

        slanp_(&norm, &uplo, &n, ap, work, &result);

        ASSERT_EQ_FLT(result, 6.0F, 0.0F, "slanp_ maximum absolute packed entry");
        ASSERT_EQ_FLT(work[0], 31.0F, 0.0F, "slanp_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_slanp_basic();
    print_test_summary("slanp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
