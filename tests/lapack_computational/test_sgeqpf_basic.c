/* Test for sgeqpf_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_sgeqpf_basic(void) {
    TEST_SUITE("sgeqpf_ basic");

    TEST_CASE("n=0 quick return succeeds");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        int jpvt[1] = {0};
        int info = -1;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};
        float work[1] = {0.0F};

        sgeqpf_(&m, &n, a, &lda, jpvt, tau, work, &info);

        ASSERT_EQ_INT(0, info, "sgeqpf_ quick return info");
    }

    TEST_CASE("1x2 factorization pivots larger column first");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int jpvt[2] = {0, 0};
        int info = -1;
        float a[2] = {1.0F, 2.0F};
        float tau[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        sgeqpf_(&m, &n, a, &lda, jpvt, tau, work, &info);

        ASSERT_EQ_INT(0, info, "sgeqpf_ factorization info");
        ASSERT_EQ_INT(2, jpvt[0], "sgeqpf_ first pivot index");
        ASSERT_EQ_INT(1, jpvt[1], "sgeqpf_ second pivot index");
        ASSERT_EQ_FLT(2.0F, fabsf(a[0]), 1.0e-5F, "sgeqpf_ leading entry magnitude");
        ASSERT_EQ_FLT(1.0F, fabsf(a[1]), 1.0e-5F, "sgeqpf_ trailing entry magnitude");
    }
}

int main(void) {
    srand(42);
    test_sgeqpf_basic();
    print_test_summary("sgeqpf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
