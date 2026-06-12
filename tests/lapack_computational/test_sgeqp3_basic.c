/* Test for sgeqp3_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_sgeqp3_basic(void) {
    TEST_SUITE("sgeqp3_ basic");

    TEST_CASE("Workspace query returns a positive size");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = -1;
        int jpvt[2] = {0, 0};
        int info = -1;
        float a[2] = {1.0F, 2.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgeqp3_ workspace query info");
        ASSERT_TRUE(work[0] >= 1.0F, "sgeqp3_ workspace query size");
    }

    TEST_CASE("1x2 factorization pivots larger column first");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int jpvt[2] = {0, 0};
        int info = -1;
        float a[2] = {1.0F, 2.0F};
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        sgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "sgeqp3_ factorization info");
        ASSERT_EQ_INT(2, jpvt[0], "sgeqp3_ first pivot index");
        ASSERT_EQ_INT(1, jpvt[1], "sgeqp3_ second pivot index");
        ASSERT_EQ_FLT(2.0F, fabsf(a[0]), 1.0e-5F, "sgeqp3_ leading entry magnitude");
        ASSERT_EQ_FLT(1.0F, fabsf(a[1]), 1.0e-5F, "sgeqp3_ trailing entry magnitude");
    }
}

int main(void) {
    srand(42);
    test_sgeqp3_basic();
    print_test_summary("sgeqp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
