/* Test for cgdmm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void cgdmm_(char *side, int *m, int *n, float *d, float *a, int *lda, float *b, int *ldb);

static void test_cgdmm_basic(void) {
    TEST_SUITE("cgdmm_ basic");

    TEST_CASE("multiplies from the left and right by a complex diagonal");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int lda = 2;
        int ldb = 2;
        float a[8] = {1.0F, 0.0F, 3.0F, 0.0F, 2.0F, 0.0F, 4.0F, 0.0F};
        float d_left[4] = {2.0F, 0.0F, 3.0F, 0.0F};
        float d_right[4] = {5.0F, 0.0F, 7.0F, 0.0F};
        float b[8] = {0.0F};

        cgdmm_(&side, &m, &n, d_left, a, &lda, b, &ldb);
        ASSERT_EQ_FLT(b[0], 2.0F, 0.0F, "left col 0 row 0 real");
        ASSERT_EQ_FLT(b[1], 0.0F, 0.0F, "left col 0 row 0 imag");
        ASSERT_EQ_FLT(b[2], 9.0F, 0.0F, "left col 0 row 1 real");
        ASSERT_EQ_FLT(b[4], 4.0F, 0.0F, "left col 1 row 0 real");
        ASSERT_EQ_FLT(b[6], 12.0F, 0.0F, "left col 1 row 1 real");

        side = 'R';
        cgdmm_(&side, &m, &n, d_right, a, &lda, b, &ldb);
        ASSERT_EQ_FLT(b[0], 5.0F, 0.0F, "right col 0 row 0 real");
        ASSERT_EQ_FLT(b[2], 15.0F, 0.0F, "right col 0 row 1 real");
        ASSERT_EQ_FLT(b[4], 14.0F, 0.0F, "right col 1 row 0 real");
        ASSERT_EQ_FLT(b[6], 28.0F, 0.0F, "right col 1 row 1 real");
    }

    TEST_CASE("zero dimensions leave output unchanged");
    {
        char side = 'L';
        int m = 0;
        int n = 2;
        int lda = 1;
        int ldb = 1;
        float d[2] = {1.0F, 0.0F};
        float a[2] = {1.0F, 0.0F};
        float b[2] = {8.0F, 9.0F};

        cgdmm_(&side, &m, &n, d, a, &lda, b, &ldb);
        ASSERT_EQ_FLT(b[0], 8.0F, 0.0F, "quick return real");
        ASSERT_EQ_FLT(b[1], 9.0F, 0.0F, "quick return imag");
    }
}

int main(void) {
    srand(42);
    test_cgdmm_basic();
    print_test_summary("cgdmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
