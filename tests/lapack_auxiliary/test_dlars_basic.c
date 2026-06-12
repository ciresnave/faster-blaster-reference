/* Tests for dlars_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlars_(char *side, int *pivot, int *direct, int *m, int *n, int *k, double *a, int *lda, int *ipiv, double *work);

static void test_dlars_basic(void) {
    TEST_SUITE("dlars_ basic");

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
        double work[1] = {0.0};
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dlars_(&side, &pivot, &direct, &m, &n, &k, a, &lda, ipiv, work);

        ASSERT_EQ_DBL(a[0], 2.0, 0.0, "dlars row swap col0 row0");
        ASSERT_EQ_DBL(a[1], 1.0, 0.0, "dlars row swap col0 row1");
        ASSERT_EQ_DBL(a[2], 4.0, 0.0, "dlars row swap col1 row0");
        ASSERT_EQ_DBL(a[3], 3.0, 0.0, "dlars row swap col1 row1");
    }

    TEST_CASE("side='R' swaps the selected columns");
    {
        char side = 'R';
        int pivot = 1;
        int direct = 0;
        int m = 2;
        int n = 2;
        int k = 1;
        int lda = 2;
        int ipiv[1] = {2};
        double work[1] = {0.0};
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dlars_(&side, &pivot, &direct, &m, &n, &k, a, &lda, ipiv, work);

        ASSERT_EQ_DBL(a[0], 3.0, 0.0, "dlars column swap col0 row0");
        ASSERT_EQ_DBL(a[1], 4.0, 0.0, "dlars column swap col0 row1");
        ASSERT_EQ_DBL(a[2], 1.0, 0.0, "dlars column swap col1 row0");
        ASSERT_EQ_DBL(a[3], 2.0, 0.0, "dlars column swap col1 row1");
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
        double work[1] = {0.0};
        double a[2] = {5.0, 6.0};

        dlars_(&side, &pivot, &direct, &m, &n, &k, a, &lda, ipiv, work);

        ASSERT_EQ_DBL(a[0], 5.0, 0.0, "dlars quick return a0");
        ASSERT_EQ_DBL(a[1], 6.0, 0.0, "dlars quick return a1");
    }
}

int main(void) {
    srand(42);
    test_dlars_basic();
    print_test_summary("dlars_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
