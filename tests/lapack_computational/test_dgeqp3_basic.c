/* Test for dgeqp3_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_dgeqp3_basic(void) {
    TEST_SUITE("dgeqp3_ basic");

    TEST_CASE("Workspace query returns a positive size");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = -1;
        int jpvt[2] = {0, 0};
        int info = -1;
        double a[2] = {1.0, 2.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgeqp3_ workspace query info");
        ASSERT_TRUE(work[0] >= 1.0, "dgeqp3_ workspace query size");
    }

    TEST_CASE("1x2 factorization pivots larger column first");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int jpvt[2] = {0, 0};
        int info = -1;
        double a[2] = {1.0, 2.0};
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dgeqp3_ factorization info");
        ASSERT_EQ_INT(2, jpvt[0], "dgeqp3_ first pivot index");
        ASSERT_EQ_INT(1, jpvt[1], "dgeqp3_ second pivot index");
        ASSERT_EQ_DBL(2.0, fabs(a[0]), 1.0e-12, "dgeqp3_ leading entry magnitude");
        ASSERT_EQ_DBL(1.0, fabs(a[1]), 1.0e-12, "dgeqp3_ trailing entry magnitude");
    }
}

int main(void) {
    srand(42);
    test_dgeqp3_basic();
    print_test_summary("dgeqp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
