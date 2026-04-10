/* Tests for dgehrd_ - double-precision Hessenberg reduction */
#include "../test_common.h"
#include <math.h>

extern void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork, int *info);

static void test_dgehrd_basic(void) {
    TEST_SUITE("dgehrd_ basic");

    TEST_CASE("n=0 quick return");
    {
        int n = 0, ilo = 1, ihi = 0, lda = 1, lwork = 1, info = -1;
        double work[1];
        dgehrd_(&n, &ilo, &ihi, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgehrd_: n=0 info");
    }

    TEST_CASE("n=1 trivial already Hessenberg");
    {
        int n = 1, ilo = 1, ihi = 1, lda = 1, lwork = 1, info = -1;
        double A[1] = {5.0};
        double work[1];
        dgehrd_(&n, &ilo, &ihi, A, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgehrd_: n=1 info");
        ASSERT_EQ_DBL(A[0], 5.0, 1.0e-12, "dgehrd_: n=1 diagonal preserved");
    }

    TEST_CASE("3x3 reduction preserves trace");
    {
        int n = 3, ilo = 1, ihi = 3, lda = 3, lwork = 64, info = -1;
        double A[9] = {2.0, 1.0, 3.0, 4.0, 5.0, 6.0, 1.0, 2.0, 3.0};
        double trace_before = A[0] + A[4] + A[8];
        double tau[2];
        double work[64];
        dgehrd_(&n, &ilo, &ihi, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgehrd_: 3x3 info");
        double trace_after = A[0] + A[4] + A[8];
        ASSERT_TRUE(fabs(trace_after - trace_before) < 1.0e-10, "dgehrd_: trace preserved");
    }

    TEST_CASE("2x2 diagonal matrix stays Hessenberg");
    {
        int n = 2, ilo = 1, ihi = 2, lda = 2, lwork = 64, info = -1;
        double A[4] = {3.0, 0.0, 0.0, 7.0};
        double tau[1];
        double work[64];
        dgehrd_(&n, &ilo, &ihi, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgehrd_: 2x2 diag info");
        ASSERT_EQ_DBL(A[0], 3.0, 1.0e-12, "dgehrd_: 2x2 A(0,0)");
        ASSERT_EQ_DBL(A[3], 7.0, 1.0e-12, "dgehrd_: 2x2 A(1,1)");
    }
}

int main(void) {
    srand(42);
    test_dgehrd_basic();
    print_test_summary("dgehrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
