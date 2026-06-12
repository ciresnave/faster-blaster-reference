/* Tests for slaks2_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slaks2_(int *n, float *a, int *lda, float *b, float *shift);

static void test_slaks2_basic(void) {
    TEST_SUITE("slaks2_ basic");

    TEST_CASE("n less than two returns zero shift");
    {
        int n = 1;
        int lda = 1;
        float a[1] = {7.0F};
        float b[1] = {3.0F};
        float shift = -1.0F;

        slaks2_(&n, a, &lda, b, &shift);

        ASSERT_EQ_FLT(shift, 0.0F, 0.0F, "slaks2 n<2 shift");
    }

    TEST_CASE("diagonal 2x2 selects the eigenvalue nearest a22");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {
            1.0F,
            0.0F,
            0.0F,
            5.0F,
        };
        float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float shift = 0.0F;

        slaks2_(&n, a, &lda, b, &shift);

        ASSERT_EQ_FLT(shift, 5.0F, 0.0F, "slaks2 diagonal shift");
    }

    TEST_CASE("nondiagonal 2x2 uses the quadratic formula on the top-left block");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {
            4.0F,
            1.0F,
            1.0F,
            3.0F,
        };
        float b[4] = {9.0F, 8.0F, 7.0F, 6.0F};
        float shift = 0.0F;

        slaks2_(&n, a, &lda, b, &shift);

        ASSERT_EQ_FLT(shift, 2.3819661F, 1.0e-6F, "slaks2 coupled shift");
    }
}

int main(void) {
    srand(42);
    test_slaks2_basic();
    print_test_summary("slaks2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
