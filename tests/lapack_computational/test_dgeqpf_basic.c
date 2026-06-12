/* Test for dgeqpf_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_dgeqpf_basic(void) {
    TEST_SUITE("dgeqpf_ basic");

    TEST_CASE("n=0 quick return succeeds");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        int jpvt[1] = {0};
        int info = -1;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double work[1] = {0.0};

        dgeqpf_(&m, &n, a, &lda, jpvt, tau, work, &info);

        ASSERT_EQ_INT(0, info, "dgeqpf_ quick return info");
    }

    TEST_CASE("1x2 factorization pivots larger column first");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int jpvt[2] = {0, 0};
        int info = -1;
        double a[2] = {1.0, 2.0};
        double tau[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dgeqpf_(&m, &n, a, &lda, jpvt, tau, work, &info);

        ASSERT_EQ_INT(0, info, "dgeqpf_ factorization info");
        ASSERT_EQ_INT(2, jpvt[0], "dgeqpf_ first pivot index");
        ASSERT_EQ_INT(1, jpvt[1], "dgeqpf_ second pivot index");
        ASSERT_EQ_DBL(2.0, fabs(a[0]), 1.0e-12, "dgeqpf_ leading entry magnitude");
        ASSERT_EQ_DBL(1.0, fabs(a[1]), 1.0e-12, "dgeqpf_ trailing entry magnitude");
    }
}

int main(void) {
    srand(42);
    test_dgeqpf_basic();
    print_test_summary("dgeqpf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
