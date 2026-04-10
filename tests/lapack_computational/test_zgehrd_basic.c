/* Tests for zgehrd_ - complex double-precision Hessenberg reduction */
#include "../test_common.h"
#include <math.h>

extern void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

static void test_zgehrd_basic(void) {
    TEST_SUITE("zgehrd_ basic");

    TEST_CASE("n=0 quick return");
    {
        int n = 0, ilo = 1, ihi = 0, lda = 1, lwork = 1, info = -1;
        zgehrd_(&n, &ilo, &ihi, NULL, &lda, NULL, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgehrd_: n=0 info");
    }

    TEST_CASE("n=1 trivial");
    {
        int n = 1, ilo = 1, ihi = 1, lda = 1, lwork = 1, info = -1;
        double _Complex A[1] = {(3.0 + 2.0 * _Complex_I)};
        zgehrd_(&n, &ilo, &ihi, A, &lda, NULL, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgehrd_: n=1 info");
        ASSERT_EQ_DBL(__real__ A[0], 3.0, 1.0e-12, "zgehrd_: n=1 real part");
        ASSERT_EQ_DBL(__imag__ A[0], 2.0, 1.0e-12, "zgehrd_: n=1 imag part");
    }

    TEST_CASE("3x3 reduction preserves trace");
    {
        int n = 3, ilo = 1, ihi = 3, lda = 3, lwork = 64, info = -1;
        double _Complex A[9] = {(2.0 + 0.0 * _Complex_I), (1.0 + 1.0 * _Complex_I), (3.0 + 0.0 * _Complex_I),
                                (4.0 + 0.0 * _Complex_I), (5.0 + 1.0 * _Complex_I), (6.0 + 0.0 * _Complex_I),
                                (1.0 + 0.0 * _Complex_I), (2.0 + 0.0 * _Complex_I), (3.0 + 1.0 * _Complex_I)};
        double _Complex trace_before = A[0] + A[4] + A[8];
        double _Complex tau[2];
        double _Complex work[64];
        zgehrd_(&n, &ilo, &ihi, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zgehrd_: 3x3 info");
        double _Complex trace_after = A[0] + A[4] + A[8];
        ASSERT_TRUE(cabs(trace_after - trace_before) < 1.0e-10, "zgehrd_: trace preserved");
    }
}

int main(void) {
    srand(42);
    test_zgehrd_basic();
    print_test_summary("zgehrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
