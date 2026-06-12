/* Test for slanb_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slanb_(const char *norm, int *n, int *k, float *ab, int *ldab, float *work, float *result);

static void test_slanb_basic(void) {
    TEST_SUITE("slanb_ basic");

    TEST_CASE("n=0 returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        int n = 0;
        int k = 5;
        int ldab = 3;
        float ab[3] = {1.0F, -2.0F, 7.0F};
        float work[2] = {12.0F, 13.0F};
        float result = -1.0F;

        slanb_(&norm, &n, &k, ab, &ldab, work, &result);

        ASSERT_EQ_FLT(result, 0.0F, 0.0F, "slanb_ zero-size norm");
        ASSERT_EQ_FLT(work[0], 12.0F, 0.0F, "slanb_ preserves work[0]");
        ASSERT_EQ_FLT(work[1], 13.0F, 0.0F, "slanb_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the full stored rectangle");
    {
        char norm = 'F';
        int n = 2;
        int k = 0;
        int ldab = 3;
        float ab[6] = {1.0F, -2.0F, 9.0F, 3.0F, 4.0F, -5.0F};
        float work[2] = {21.0F, 22.0F};
        float result = -1.0F;

        slanb_(&norm, &n, &k, ab, &ldab, work, &result);

        ASSERT_EQ_FLT(result, 11.6619038F, 1.0E-5F, "slanb_ Frobenius norm over all stored entries");
        ASSERT_EQ_FLT(work[0], 21.0F, 0.0F, "slanb_ Frobenius path preserves work[0]");
        ASSERT_EQ_FLT(work[1], 22.0F, 0.0F, "slanb_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute stored entry");
    {
        char norm = 'M';
        int n = 2;
        int k = 1;
        int ldab = 3;
        float ab[6] = {-1.0F, 2.0F, -9.0F, 3.0F, -4.0F, 5.0F};
        float work[1] = {31.0F};
        float result = -1.0F;

        slanb_(&norm, &n, &k, ab, &ldab, work, &result);

        ASSERT_EQ_FLT(result, 9.0F, 0.0F, "slanb_ maximum absolute entry");
        ASSERT_EQ_FLT(work[0], 31.0F, 0.0F, "slanb_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_slanb_basic();
    print_test_summary("slanb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
