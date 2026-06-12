/* Test for zgdmm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zgdmm_(const char *side, const int *m, const int *n, const double *d, const double *a, const int *lda, double *b, const int *ldb);

static void test_zgdmm_basic(void) {
    TEST_SUITE("zgdmm_ basic");

    TEST_CASE("multiplies from the left and right by a complex diagonal");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double a[8] = {1.0, 0.0, 3.0, 0.0, 2.0, 0.0, 4.0, 0.0};
        double d_left[4] = {2.0, 0.0, 3.0, 0.0};
        double d_right[4] = {5.0, 0.0, 7.0, 0.0};
        double b[8] = {0.0};

        zgdmm_(&side, &m, &n, d_left, a, &lda, b, &ldb);
        ASSERT_EQ_DBL(b[0], 2.0, 0.0, "left col 0 row 0 real");
        ASSERT_EQ_DBL(b[1], 0.0, 0.0, "left col 0 row 0 imag");
        ASSERT_EQ_DBL(b[2], 9.0, 0.0, "left col 0 row 1 real");
        ASSERT_EQ_DBL(b[4], 4.0, 0.0, "left col 1 row 0 real");
        ASSERT_EQ_DBL(b[6], 12.0, 0.0, "left col 1 row 1 real");

        side = 'R';
        zgdmm_(&side, &m, &n, d_right, a, &lda, b, &ldb);
        ASSERT_EQ_DBL(b[0], 5.0, 0.0, "right col 0 row 0 real");
        ASSERT_EQ_DBL(b[2], 15.0, 0.0, "right col 0 row 1 real");
        ASSERT_EQ_DBL(b[4], 14.0, 0.0, "right col 1 row 0 real");
        ASSERT_EQ_DBL(b[6], 28.0, 0.0, "right col 1 row 1 real");
    }

    TEST_CASE("zero dimensions leave output unchanged");
    {
        char side = 'L';
        int m = 0;
        int n = 2;
        int lda = 1;
        int ldb = 1;
        double d[2] = {1.0, 0.0};
        double a[2] = {1.0, 0.0};
        double b[2] = {8.0, 9.0};

        zgdmm_(&side, &m, &n, d, a, &lda, b, &ldb);
        ASSERT_EQ_DBL(b[0], 8.0, 0.0, "quick return real");
        ASSERT_EQ_DBL(b[1], 9.0, 0.0, "quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zgdmm_basic();
    print_test_summary("zgdmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
