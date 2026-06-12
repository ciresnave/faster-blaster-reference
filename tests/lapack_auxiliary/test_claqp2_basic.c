/* Tests for claqp2_ */
#include "../test_common.h"
#include <stdio.h>

extern void claqp2_(int *m, int *n, int *offset, float _Complex *a, int *lda, int *jpvt, float _Complex *tau,
                    float *vn1, float *vn2, float _Complex *work);

static void test_claqp2_pivots_largest_column(void) {
    TEST_SUITE("claqp2_ basic");
    TEST_CASE("Pivots the largest complex column first");
    {
        int m = 3;
        int n = 2;
        int offset = 0;
        int lda = 3;
        float _Complex a[6] = {csetf(1.0f, 1.0f), csetf(2.0f, 0.0f), csetf(0.0f, 0.0f),
                               csetf(2.0f, 2.0f), csetf(4.0f, 0.0f), csetf(0.0f, 0.0f)};
        int jpvt[2] = {1, 2};
        float _Complex tau[2] = {csetf(0.0f, 0.0f), csetf(0.0f, 0.0f)};
        float vn1[2] = {0.0f, 0.0f};
        float vn2[2] = {0.0f, 0.0f};
        float _Complex work[2] = {csetf(-1.0f, 0.0f), csetf(-1.0f, 0.0f)};

        claqp2_(&m, &n, &offset, a, &lda, jpvt, tau, vn1, vn2, work);

        ASSERT_EQ_INT(jpvt[0], 2, "claqp2_ chooses the stronger pivot column");
        ASSERT_EQ_INT(jpvt[1], 1, "claqp2_ preserves the remaining column order");
        ASSERT_EQ_FLT(cabsf(a[0]), sqrtf(24.0f), 1.0e-5f, "claqp2_ stores the leading column norm on the diagonal");
        ASSERT_EQ_FLT(cabsf(a[4]), 0.0f, 1.0e-5f, "claqp2_ annihilates the second-column row-1 entry");
        ASSERT_EQ_FLT(cabsf(a[5]), 0.0f, 1.0e-5f, "claqp2_ annihilates the second-column row-2 entry");
        ASSERT_TRUE(cabsf(tau[0]) > 0.0f, "claqp2_ produces a non-trivial reflector");
        ASSERT_EQ_FLT(vn1[1], 0.0f, 1.0e-6f, "claqp2_ recomputes zero trailing norm for the proportional column");
    }
}

static void test_claqp2_quick_return(void) {
    TEST_CASE("Quick return when offset exhausts rows");
    {
        int m = 2;
        int n = 2;
        int offset = 2;
        int lda = 2;
        float _Complex a[4] = {csetf(1.0f, 2.0f), csetf(3.0f, 4.0f), csetf(5.0f, 6.0f), csetf(7.0f, 8.0f)};
        int jpvt[2] = {7, 8};
        float _Complex tau[2] = {csetf(5.0f, 1.0f), csetf(6.0f, -1.0f)};
        float vn1[2] = {1.0f, 2.0f};
        float vn2[2] = {3.0f, 4.0f};
        float _Complex work[2] = {csetf(9.0f, 0.0f), csetf(10.0f, 0.0f)};

        claqp2_(&m, &n, &offset, a, &lda, jpvt, tau, vn1, vn2, work);

        ASSERT_EQ_INT(jpvt[0], 7, "claqp2_ quick return leaves jpvt[0] unchanged");
        ASSERT_EQ_INT(jpvt[1], 8, "claqp2_ quick return leaves jpvt[1] unchanged");
        ASSERT_EQ_FLT(cabsf(tau[0] - csetf(5.0f, 1.0f)), 0.0f, 1.0e-6f, "claqp2_ quick return leaves tau[0] unchanged");
        ASSERT_EQ_FLT(cabsf(a[0] - csetf(1.0f, 2.0f)), 0.0f, 1.0e-6f,
                      "claqp2_ quick return leaves matrix entries unchanged");
    }
}

int main(void) {
    srand(42);
    test_claqp2_pivots_largest_column();
    test_claqp2_quick_return();
    print_test_summary("claqp2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
