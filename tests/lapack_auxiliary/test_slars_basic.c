/* Tests for slars_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slars_(char *side, int *pivot, int *direct, int *m, int *n, int *k, float *a, int *lda, int *ipiv, float *work);

static void test_slars_basic(void) {
    TEST_SUITE("slars_ basic");

    TEST_CASE("side='L' swaps the selected rows");
    {
        char side = 'L';
        int pivot = 1;
        int direct = 0;
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 2;
        int ipiv[1] = {2};
        float work[1] = {0.0F};
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        slars_(&side, &pivot, &direct, &m, &n, &k, a, &lda, ipiv, work);

        ASSERT_EQ_FLT(a[0], 2.0F, 0.0F, "slars row swap col0 row0");
        ASSERT_EQ_FLT(a[1], 1.0F, 0.0F, "slars row swap col0 row1");
        ASSERT_EQ_FLT(a[2], 4.0F, 0.0F, "slars row swap col1 row0");
        ASSERT_EQ_FLT(a[3], 3.0F, 0.0F, "slars row swap col1 row1");
    }

    TEST_CASE("side='R' leaves the matrix unchanged in the current implementation");
    {
        char side = 'R';
        int pivot = 1;
        int direct = 0;
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 2;
        int ipiv[1] = {2};
        float work[1] = {0.0F};
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        slars_(&side, &pivot, &direct, &m, &n, &k, a, &lda, ipiv, work);

        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "slars side R keeps a0");
        ASSERT_EQ_FLT(a[1], 2.0F, 0.0F, "slars side R keeps a1");
        ASSERT_EQ_FLT(a[2], 3.0F, 0.0F, "slars side R keeps a2");
        ASSERT_EQ_FLT(a[3], 4.0F, 0.0F, "slars side R keeps a3");
    }

    TEST_CASE("nonpositive dimensions return immediately");
    {
        char side = 'L';
        int pivot = 1;
        int direct = 0;
        int m = 0;
        int n = 2;
        int k = 1;
        int lda = 1;
        int ipiv[1] = {2};
        float work[1] = {0.0F};
        float a[2] = {5.0F, 6.0F};

        slars_(&side, &pivot, &direct, &m, &n, &k, a, &lda, ipiv, work);

        ASSERT_EQ_FLT(a[0], 5.0F, 0.0F, "slars quick return a0");
        ASSERT_EQ_FLT(a[1], 6.0F, 0.0F, "slars quick return a1");
    }
}

int main(void) {
    srand(42);
    test_slars_basic();
    print_test_summary("slars_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
