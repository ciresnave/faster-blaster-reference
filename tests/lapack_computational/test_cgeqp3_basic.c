/* Test for cgeqp3_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_cgeqp3_basic(void) {
    TEST_SUITE("cgeqp3_ basic");

    TEST_CASE("Workspace query returns a positive size");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = -1;
        int jpvt[2] = {0, 0};
        int info = -1;
        float _Complex a[2] = {1.0F, 2.0F};
        float _Complex tau[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeqp3_ workspace query info");
        ASSERT_TRUE(crealf(work[0]) >= 1.0F, "cgeqp3_ workspace query size");
    }

    TEST_CASE("1x2 factorization pivots larger column first");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int lwork = 1;
        int jpvt[2] = {0, 0};
        int info = -1;
        float _Complex a[2] = {1.0F, 2.0F};
        float _Complex tau[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cgeqp3_(&m, &n, a, &lda, jpvt, tau, work, &lwork, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeqp3_ factorization info");
        ASSERT_EQ_INT(2, jpvt[0], "cgeqp3_ first pivot index");
        ASSERT_EQ_INT(1, jpvt[1], "cgeqp3_ second pivot index");
        ASSERT_EQ_FLT(2.0F, hypotf(crealf(a[0]), cimagf(a[0])), 1.0e-5F, "cgeqp3_ leading entry magnitude");
        ASSERT_EQ_FLT(1.0F, hypotf(crealf(a[1]), cimagf(a[1])), 1.0e-5F, "cgeqp3_ trailing entry magnitude");
    }
}

int main(void) {
    srand(42);
    test_cgeqp3_basic();
    print_test_summary("cgeqp3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
