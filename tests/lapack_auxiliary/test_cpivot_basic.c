/* Test for cpivot_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void cpivot_(char *direct, char *pivoting, int *m, int *n, float *a, int *lda, int *ipiv);

static void test_cpivot_basic(void) {
    TEST_SUITE("cpivot_ basic");

    TEST_CASE("applies the current row-major pivot walk");
    {
        char direct = 'F';
        char pivoting = 'R';
        int m = 2;
        int n = 2;
        int lda = 2;
        int ipiv[2] = {1, 1};
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        cpivot_(&direct, &pivoting, &m, &n, a, &lda, ipiv);
        ASSERT_EQ_FLT(a[0], 3.0F, 0.0F, "row 0 col 0");
        ASSERT_EQ_FLT(a[1], 4.0F, 0.0F, "row 0 col 1");
        ASSERT_EQ_FLT(a[2], 1.0F, 0.0F, "row 1 col 0");
        ASSERT_EQ_FLT(a[3], 2.0F, 0.0F, "row 1 col 1");
    }

    TEST_CASE("null inputs or zero rows leave storage unchanged");
    {
        char direct = 'F';
        char pivoting = 'R';
        int m = 0;
        int n = 2;
        int lda = 2;
        int ipiv[1] = {0};
        float a[4] = {8.0F, 9.0F, 7.0F, 6.0F};

        cpivot_(&direct, &pivoting, &m, &n, a, &lda, ipiv);
        ASSERT_EQ_FLT(a[0], 8.0F, 0.0F, "zero rows quick return");

        cpivot_(&direct, &pivoting, &n, &n, NULL, &lda, ipiv);
        ASSERT_EQ_FLT(a[1], 9.0F, 0.0F, "null matrix does not disturb external state");
    }
}

int main(void) {
    srand(42);
    test_cpivot_basic();
    print_test_summary("cpivot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
