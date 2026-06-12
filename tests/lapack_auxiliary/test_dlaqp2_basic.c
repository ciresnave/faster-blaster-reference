/* Tests for dlaqp2_ */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqp2_(int *m, int *n, int *offset, double *a, int *lda, int *jpvt, double *tau, double *vn1, double *vn2,
                    double *work);

static void test_dlaqp2_pivots_largest_column(void) {
    TEST_SUITE("dlaqp2_ basic");
    TEST_CASE("Pivots the largest column first");
    {
        int m = 3;
        int n = 2;
        int offset = 0;
        int lda = 3;
        double a[6] = {3.0, 4.0, 0.0, 6.0, 8.0, 0.0};
        int jpvt[2] = {1, 2};
        double tau[2] = {0.0, 0.0};
        double vn1[2] = {0.0, 0.0};
        double vn2[2] = {0.0, 0.0};
        double work[2] = {-1.0, -1.0};

        dlaqp2_(&m, &n, &offset, a, &lda, jpvt, tau, vn1, vn2, work);

        ASSERT_EQ_INT(jpvt[0], 2, "dlaqp2_ chooses the stronger pivot column");
        ASSERT_EQ_INT(jpvt[1], 1, "dlaqp2_ preserves the remaining column order");
        ASSERT_EQ_DBL(fabs(a[0]), 10.0, 1.0e-10, "dlaqp2_ stores the leading column norm on the diagonal");
        ASSERT_EQ_DBL(fabs(a[4]), 0.0, 1.0e-10, "dlaqp2_ annihilates the second-column row-1 entry");
        ASSERT_EQ_DBL(fabs(a[5]), 0.0, 1.0e-10, "dlaqp2_ annihilates the second-column row-2 entry");
        ASSERT_TRUE(fabs(tau[0]) > 0.0, "dlaqp2_ produces a non-trivial reflector");
        ASSERT_EQ_DBL(tau[1], 0.0, 1.0e-12, "dlaqp2_ leaves a zero reflector for the exhausted second step");
        ASSERT_EQ_DBL(vn1[1], 0.0, 1.0e-12, "dlaqp2_ recomputes zero trailing norm for the proportional column");
    }
}

static void test_dlaqp2_quick_return(void) {
    TEST_CASE("Quick return when offset exhausts rows");
    {
        int m = 2;
        int n = 2;
        int offset = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        int jpvt[2] = {7, 8};
        double tau[2] = {5.0, 6.0};
        double vn1[2] = {1.0, 2.0};
        double vn2[2] = {3.0, 4.0};
        double work[2] = {9.0, 10.0};

        dlaqp2_(&m, &n, &offset, a, &lda, jpvt, tau, vn1, vn2, work);

        ASSERT_EQ_INT(jpvt[0], 7, "dlaqp2_ quick return leaves jpvt[0] unchanged");
        ASSERT_EQ_INT(jpvt[1], 8, "dlaqp2_ quick return leaves jpvt[1] unchanged");
        ASSERT_EQ_DBL(tau[0], 5.0, 0.0, "dlaqp2_ quick return leaves tau[0] unchanged");
        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dlaqp2_ quick return leaves matrix entries unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlaqp2_pivots_largest_column();
    test_dlaqp2_quick_return();
    print_test_summary("dlaqp2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
