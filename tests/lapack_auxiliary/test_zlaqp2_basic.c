/* Tests for zlaqp2_ */
#include "../test_common.h"
#include <stdio.h>

extern void zlaqp2_(int *m, int *n, int *offset, double _Complex *a, int *lda, int *jpvt, double _Complex *tau,
                    double *vn1, double *vn2, double _Complex *work);

static void test_zlaqp2_pivots_largest_column(void) {
    TEST_SUITE("zlaqp2_ basic");
    TEST_CASE("Pivots the largest complex column first");
    {
        int m = 3;
        int n = 2;
        int offset = 0;
        int lda = 3;
        double _Complex a[6] = {cset(1.0, 1.0), cset(2.0, 0.0), cset(0.0, 0.0),
                                cset(2.0, 2.0), cset(4.0, 0.0), cset(0.0, 0.0)};
        int jpvt[2] = {1, 2};
        double _Complex tau[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};
        double vn1[2] = {0.0, 0.0};
        double vn2[2] = {0.0, 0.0};
        double _Complex work[2] = {cset(-1.0, 0.0), cset(-1.0, 0.0)};

        zlaqp2_(&m, &n, &offset, a, &lda, jpvt, tau, vn1, vn2, work);

        ASSERT_EQ_INT(jpvt[0], 2, "zlaqp2_ chooses the stronger pivot column");
        ASSERT_EQ_INT(jpvt[1], 1, "zlaqp2_ preserves the remaining column order");
        ASSERT_EQ_DBL(cabs(a[0]), sqrt(24.0), 1.0e-10, "zlaqp2_ stores the leading column norm on the diagonal");
        ASSERT_EQ_DBL(cabs(a[4]), 0.0, 1.0e-10, "zlaqp2_ annihilates the second-column row-1 entry");
        ASSERT_EQ_DBL(cabs(a[5]), 0.0, 1.0e-10, "zlaqp2_ annihilates the second-column row-2 entry");
        ASSERT_TRUE(cabs(tau[0]) > 0.0, "zlaqp2_ produces a non-trivial reflector");
        ASSERT_EQ_DBL(vn1[1], 0.0, 1.0e-12, "zlaqp2_ recomputes zero trailing norm for the proportional column");
    }
}

static void test_zlaqp2_quick_return(void) {
    TEST_CASE("Quick return when offset exhausts rows");
    {
        int m = 2;
        int n = 2;
        int offset = 2;
        int lda = 2;
        double _Complex a[4] = {cset(1.0, 2.0), cset(3.0, 4.0), cset(5.0, 6.0), cset(7.0, 8.0)};
        int jpvt[2] = {7, 8};
        double _Complex tau[2] = {cset(5.0, 1.0), cset(6.0, -1.0)};
        double vn1[2] = {1.0, 2.0};
        double vn2[2] = {3.0, 4.0};
        double _Complex work[2] = {cset(9.0, 0.0), cset(10.0, 0.0)};

        zlaqp2_(&m, &n, &offset, a, &lda, jpvt, tau, vn1, vn2, work);

        ASSERT_EQ_INT(jpvt[0], 7, "zlaqp2_ quick return leaves jpvt[0] unchanged");
        ASSERT_EQ_INT(jpvt[1], 8, "zlaqp2_ quick return leaves jpvt[1] unchanged");
        ASSERT_EQ_DBL(cabs(tau[0] - cset(5.0, 1.0)), 0.0, 1.0e-12, "zlaqp2_ quick return leaves tau[0] unchanged");
        ASSERT_EQ_DBL(cabs(a[0] - cset(1.0, 2.0)), 0.0, 1.0e-12,
                      "zlaqp2_ quick return leaves matrix entries unchanged");
    }
}

int main(void) {
    srand(42);
    test_zlaqp2_pivots_largest_column();
    test_zlaqp2_quick_return();
    print_test_summary("zlaqp2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
