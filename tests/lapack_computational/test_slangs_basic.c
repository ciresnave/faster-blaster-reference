/* Test for slangs_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slangs_(const char *norm, int *m, int *n, float *a, int *lda, float *work, float *result);

static void test_slangs_basic(void) {
    TEST_SUITE("slangs_ basic");

    TEST_CASE("zero-size matrix returns a zero norm and leaves work untouched");
    {
        char norm = 'M';
        int m = 0;
        int n = 2;
        int lda = 3;
        float a[3] = {1.0F, -2.0F, 7.0F};
        float work[2] = {12.0F, 13.0F};
        float result = -1.0F;

        slangs_(&norm, &m, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 0.0F, 0.0F, "slangs_ zero-size norm");
        ASSERT_EQ_FLT(work[0], 12.0F, 0.0F, "slangs_ preserves work[0]");
        ASSERT_EQ_FLT(work[1], 13.0F, 0.0F, "slangs_ preserves work[1]");
    }

    TEST_CASE("uppercase F computes a Frobenius norm over the active rectangular block");
    {
        char norm = 'F';
        int m = 2;
        int n = 3;
        int lda = 3;
        float a[9] = {1.0F, -2.0F, 91.0F, 3.0F, 4.0F, 92.0F, -5.0F, 6.0F, 93.0F};
        float work[2] = {21.0F, 22.0F};
        float result = -1.0F;

        slangs_(&norm, &m, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 9.53939201F, 1.0E-5F, "slangs_ Frobenius norm over active entries");
        ASSERT_EQ_FLT(work[0], 21.0F, 0.0F, "slangs_ Frobenius path preserves work[0]");
        ASSERT_EQ_FLT(work[1], 22.0F, 0.0F, "slangs_ Frobenius path preserves work[1]");
    }

    TEST_CASE("non-F norms use the maximum absolute active entry");
    {
        char norm = 'M';
        int m = 2;
        int n = 3;
        int lda = 3;
        float a[9] = {-1.0F, 2.0F, 51.0F, 3.0F, -4.0F, 52.0F, -5.0F, 6.0F, 53.0F};
        float work[1] = {31.0F};
        float result = -1.0F;

        slangs_(&norm, &m, &n, a, &lda, work, &result);

        ASSERT_EQ_FLT(result, 6.0F, 0.0F, "slangs_ maximum absolute active entry");
        ASSERT_EQ_FLT(work[0], 31.0F, 0.0F, "slangs_ max path preserves work");
    }
}

int main(void) {
    srand(42);
    test_slangs_basic();
    print_test_summary("slangs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
