/* Tests for dlaks2_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaks2_(int *n, double *a, int *lda, double *b, double *shift);

static void test_dlaks2_basic(void) {
    TEST_SUITE("dlaks2_ basic");

    TEST_CASE("n less than two returns zero shift");
    {
        int n = 1;
        int lda = 1;
        double a[1] = {7.0};
        double b[1] = {3.0};
        double shift = -1.0;

        dlaks2_(&n, a, &lda, b, &shift);

        ASSERT_EQ_DBL(shift, 0.0, 0.0, "dlaks2 n<2 shift");
    }

    TEST_CASE("diagonal 2x2 selects the eigenvalue nearest a22");
    {
        int n = 2;
        int lda = 2;
        double a[4] = {
            1.0,
            0.0,
            0.0,
            5.0,
        };
        double b[4] = {0.0, 0.0, 0.0, 0.0};
        double shift = 0.0;

        dlaks2_(&n, a, &lda, b, &shift);

        ASSERT_EQ_DBL(shift, 5.0, 0.0, "dlaks2 diagonal shift");
    }

    TEST_CASE("nondiagonal 2x2 uses the quadratic formula on the top-left block");
    {
        int n = 2;
        int lda = 2;
        double a[4] = {
            4.0,
            1.0,
            1.0,
            3.0,
        };
        double b[4] = {9.0, 8.0, 7.0, 6.0};
        double shift = 0.0;

        dlaks2_(&n, a, &lda, b, &shift);

        ASSERT_EQ_DBL(shift, 2.381966011250105, 1.0e-12, "dlaks2 coupled shift");
    }
}

int main(void) {
    srand(42);
    test_dlaks2_basic();
    print_test_summary("dlaks2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
