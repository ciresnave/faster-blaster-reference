/* Test for dlaccl_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaccl_(int *m, int *n, double *a, int *lda, double *c);

static void test_dlaccl_basic(void) {
    TEST_SUITE("dlaccl_ basic");

    TEST_CASE("scales each column by the corresponding factor");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        double a[6] = {1.0, 2.0, 7.0, 3.0, 4.0, 7.0};
        double c[2] = {10.0, -1.0};

        dlaccl_(&m, &n, a, &lda, c);

        ASSERT_EQ_DBL(a[0], 10.0, 0.0, "col 0 row 0");
        ASSERT_EQ_DBL(a[1], 20.0, 0.0, "col 0 row 1");
        ASSERT_EQ_DBL(a[3], -3.0, 0.0, "col 1 row 0");
        ASSERT_EQ_DBL(a[4], -4.0, 0.0, "col 1 row 1");
        ASSERT_EQ_DBL(a[2], 7.0, 0.0, "guard 0");
        ASSERT_EQ_DBL(a[5], 7.0, 0.0, "guard 1");
    }

    TEST_CASE("zero dimensions leave the matrix unchanged");
    {
        int m = 0;
        int n = 2;
        int lda = 1;
        double a[1] = {8.0};
        double c[2] = {10.0, 20.0};

        dlaccl_(&m, &n, a, &lda, c);
        ASSERT_EQ_DBL(a[0], 8.0, 0.0, "quick return matrix");
    }
}

int main(void) {
    srand(42);
    test_dlaccl_basic();
    print_test_summary("dlaccl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
