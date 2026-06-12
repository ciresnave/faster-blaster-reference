/* Test for zgeqpf_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_zgeqpf_basic(void) {
    TEST_SUITE("zgeqpf_ basic");

    TEST_CASE("n=0 quick return succeeds");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        int jpvt[1] = {0};
        int info = -1;
        double _Complex a[1] = {0.0};
        double _Complex tau[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[1] = {0.0};

        zgeqpf_(&m, &n, a, &lda, jpvt, tau, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeqpf_ quick return info");
    }

    TEST_CASE("1x2 factorization pivots larger column first");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int jpvt[2] = {0, 0};
        int info = -1;
        double _Complex a[2] = {1.0, 2.0};
        double _Complex tau[1] = {0.0};
        double _Complex work[1] = {0.0};
        double rwork[2] = {0.0, 0.0};

        zgeqpf_(&m, &n, a, &lda, jpvt, tau, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "zgeqpf_ factorization info");
        ASSERT_EQ_INT(2, jpvt[0], "zgeqpf_ first pivot index");
        ASSERT_EQ_INT(1, jpvt[1], "zgeqpf_ second pivot index");
        ASSERT_EQ_DBL(2.0, hypot(creal(a[0]), cimag(a[0])), 1.0e-12, "zgeqpf_ leading entry magnitude");
        ASSERT_EQ_DBL(1.0, hypot(creal(a[1]), cimag(a[1])), 1.0e-12, "zgeqpf_ trailing entry magnitude");
    }
}

int main(void) {
    srand(42);
    test_zgeqpf_basic();
    print_test_summary("zgeqpf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
