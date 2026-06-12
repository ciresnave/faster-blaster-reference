/* Test for zgeqp3_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_zgeqp3_basic(void) {
    TEST_SUITE("zgeqp3_ basic");

    TEST_CASE("Workspace query returns a positive size");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = -1;
        int jpvt[2] = {0, 0};
        int info = -1;
        double _Complex a[2] = {1.0, 2.0};
        double _Complex tau[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[2] = {0.0, 0.0};

        zgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeqp3_ workspace query info");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zgeqp3_ workspace query size");
    }

    TEST_CASE("1x2 factorization pivots larger column first");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int jpvt[2] = {0, 0};
        int info = -1;
        double _Complex a[2] = {1.0, 2.0};
        double _Complex tau[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[2] = {0.0, 0.0};

        zgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeqp3_ factorization info");
        ASSERT_EQ_INT(2, jpvt[0], "zgeqp3_ first pivot index");
        ASSERT_EQ_INT(1, jpvt[1], "zgeqp3_ second pivot index");
        ASSERT_EQ_DBL(2.0, hypot(creal(a[0]), cimag(a[0])), 1.0e-12, "zgeqp3_ leading entry magnitude");
        ASSERT_EQ_DBL(1.0, hypot(creal(a[1]), cimag(a[1])), 1.0e-12, "zgeqp3_ trailing entry magnitude");
    }
}

int main(void) {
    srand(42);
    test_zgeqp3_basic();
    print_test_summary("zgeqp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
