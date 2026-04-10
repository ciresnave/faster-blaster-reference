/* Tests for cgehrd_ - complex single-precision Hessenberg reduction */
#include "../test_common.h"
#include <math.h>

extern void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work,
                    int *lwork, int *info);

static void test_cgehrd_basic(void) {
    TEST_SUITE("cgehrd_ basic");

    TEST_CASE("n=0 quick return");
    {
        int n = 0, ilo = 1, ihi = 0, lda = 1, lwork = 1, info = -1;
        cgehrd_(&n, &ilo, &ihi, NULL, &lda, NULL, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgehrd_: n=0 info");
    }

    TEST_CASE("n=1 trivial");
    {
        int n = 1, ilo = 1, ihi = 1, lda = 1, lwork = 1, info = -1;
        float _Complex A[1] = {(3.0F + 2.0F * _Complex_I)};
        cgehrd_(&n, &ilo, &ihi, A, &lda, NULL, NULL, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgehrd_: n=1 info");
        ASSERT_EQ_FLT(__real__ A[0], 3.0F, 1.0e-6F, "cgehrd_: n=1 real part");
        ASSERT_EQ_FLT(__imag__ A[0], 2.0F, 1.0e-6F, "cgehrd_: n=1 imag part");
    }

    TEST_CASE("3x3 reduction preserves trace");
    {
        int n = 3, ilo = 1, ihi = 3, lda = 3, lwork = 64, info = -1;
        float _Complex A[9] = {(2.0F + 0.0F * _Complex_I), (1.0F + 1.0F * _Complex_I), (3.0F + 0.0F * _Complex_I),
                               (4.0F + 0.0F * _Complex_I), (5.0F + 1.0F * _Complex_I), (6.0F + 0.0F * _Complex_I),
                               (1.0F + 0.0F * _Complex_I), (2.0F + 0.0F * _Complex_I), (3.0F + 1.0F * _Complex_I)};
        float _Complex trace_before = A[0] + A[4] + A[8];
        float _Complex tau[2];
        float _Complex work[64];
        cgehrd_(&n, &ilo, &ihi, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "cgehrd_: 3x3 info");
        float _Complex trace_after = A[0] + A[4] + A[8];
        ASSERT_TRUE(cabsf(trace_after - trace_before) < 1.0e-4F, "cgehrd_: trace preserved");
    }
}

int main(void) {
    srand(42);
    test_cgehrd_basic();
    print_test_summary("cgehrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
