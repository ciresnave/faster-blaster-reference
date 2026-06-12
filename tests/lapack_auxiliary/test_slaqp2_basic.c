/* Tests for slaqp2_ */
#include "../test_common.h"
#include <stdio.h>

extern void slaqp2_(int *m, int *n, int *offset, float *a, int *lda, int *jpvt, float *tau, float *vn1, float *vn2,
                    float *work);

static void test_slaqp2_pivots_largest_column(void) {
    TEST_SUITE("slaqp2_ basic");
    TEST_CASE("Pivots the largest column first");
    {
        int m = 3;
        int n = 2;
        int offset = 0;
        int lda = 3;
        float a[6] = {3.0f, 4.0f, 0.0f, 6.0f, 8.0f, 0.0f};
        int jpvt[2] = {1, 2};
        float tau[2] = {0.0f, 0.0f};
        float vn1[2] = {0.0f, 0.0f};
        float vn2[2] = {0.0f, 0.0f};
        float work[2] = {-1.0f, -1.0f};

        slaqp2_(&m, &n, &offset, a, &lda, jpvt, tau, vn1, vn2, work);

        ASSERT_EQ_INT(jpvt[0], 2, "slaqp2_ chooses the stronger pivot column");
        ASSERT_EQ_INT(jpvt[1], 1, "slaqp2_ preserves the remaining column order");
        ASSERT_EQ_FLT(fabsf(a[0]), 10.0f, 1.0e-5f, "slaqp2_ stores the leading column norm on the diagonal");
        ASSERT_EQ_FLT(fabsf(a[4]), 0.0f, 1.0e-5f, "slaqp2_ annihilates the second-column row-1 entry");
        ASSERT_EQ_FLT(fabsf(a[5]), 0.0f, 1.0e-5f, "slaqp2_ annihilates the second-column row-2 entry");
        ASSERT_TRUE(fabsf(tau[0]) > 0.0f, "slaqp2_ produces a non-trivial reflector");
        ASSERT_EQ_FLT(tau[1], 0.0f, 1.0e-6f, "slaqp2_ leaves a zero reflector for the exhausted second step");
        ASSERT_EQ_FLT(vn1[1], 0.0f, 1.0e-6f, "slaqp2_ recomputes zero trailing norm for the proportional column");
    }
}

static void test_slaqp2_quick_return(void) {
    TEST_CASE("Quick return when offset exhausts rows");
    {
        int m = 2;
        int n = 2;
        int offset = 2;
        int lda = 2;
        float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        int jpvt[2] = {7, 8};
        float tau[2] = {5.0f, 6.0f};
        float vn1[2] = {1.0f, 2.0f};
        float vn2[2] = {3.0f, 4.0f};
        float work[2] = {9.0f, 10.0f};

        slaqp2_(&m, &n, &offset, a, &lda, jpvt, tau, vn1, vn2, work);

        ASSERT_EQ_INT(jpvt[0], 7, "slaqp2_ quick return leaves jpvt[0] unchanged");
        ASSERT_EQ_INT(jpvt[1], 8, "slaqp2_ quick return leaves jpvt[1] unchanged");
        ASSERT_EQ_FLT(tau[0], 5.0f, 0.0f, "slaqp2_ quick return leaves tau[0] unchanged");
        ASSERT_EQ_FLT(a[0], 1.0f, 0.0f, "slaqp2_ quick return leaves matrix entries unchanged");
    }
}

int main(void) {
    srand(42);
    test_slaqp2_pivots_largest_column();
    test_slaqp2_quick_return();
    print_test_summary("slaqp2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
