/* Test for dlacul_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlacul_(int *m, int *n, double *a, int *lda, double *r);

static void test_dlacul_basic(void) {
    TEST_SUITE("dlacul_ basic");

    TEST_CASE("scales each row by the corresponding factor");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        double a[6] = {1.0, 2.0, 7.0, 3.0, 4.0, 7.0};
        double r[2] = {10.0, -1.0};

        dlacul_(&m, &n, a, &lda, r);

        ASSERT_EQ_DBL(a[0], 10.0, 0.0, "row 0 col 0");
        ASSERT_EQ_DBL(a[1], -2.0, 0.0, "row 1 col 0");
        ASSERT_EQ_DBL(a[3], 30.0, 0.0, "row 0 col 1");
        ASSERT_EQ_DBL(a[4], -4.0, 0.0, "row 1 col 1");
        ASSERT_EQ_DBL(a[2], 7.0, 0.0, "guard 0");
        ASSERT_EQ_DBL(a[5], 7.0, 0.0, "guard 1");
    }

    TEST_CASE("zero dimensions leave the matrix unchanged");
    {
        int m = 0;
        int n = 2;
        int lda = 1;
        double a[1] = {8.0};
        double r[2] = {10.0, 20.0};

        dlacul_(&m, &n, a, &lda, r);
        ASSERT_EQ_DBL(a[0], 8.0, 0.0, "quick return matrix");
    }
}

int main(void) {
    srand(42);
    test_dlacul_basic();
    print_test_summary("dlacul_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
