/* Test for cgeqpf_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_cgeqpf_basic(void) {
    TEST_SUITE("cgeqpf_ basic");

    TEST_CASE("n=0 quick return succeeds");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        int jpvt[1] = {0};
        int info = -1;
        float _Complex a[1] = {0.0F};
        float _Complex tau[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[1] = {0.0F};

        cgeqpf_(&m, &n, a, &lda, jpvt, tau, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeqpf_ quick return info");
    }

    TEST_CASE("1x2 factorization pivots larger column first");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int jpvt[2] = {0, 0};
        int info = -1;
        float _Complex a[2] = {1.0F, 2.0F};
        float _Complex tau[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        float rwork[2] = {0.0F, 0.0F};

        cgeqpf_(&m, &n, a, &lda, jpvt, tau, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "cgeqpf_ factorization info");
        ASSERT_EQ_INT(2, jpvt[0], "cgeqpf_ first pivot index");
        ASSERT_EQ_INT(1, jpvt[1], "cgeqpf_ second pivot index");
        ASSERT_EQ_FLT(2.0F, hypotf(crealf(a[0]), cimagf(a[0])), 1.0e-5F, "cgeqpf_ leading entry magnitude");
        ASSERT_EQ_FLT(1.0F, hypotf(crealf(a[1]), cimagf(a[1])), 1.0e-5F, "cgeqpf_ trailing entry magnitude");
    }
}

int main(void) {
    srand(42);
    test_cgeqpf_basic();
    print_test_summary("cgeqpf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
