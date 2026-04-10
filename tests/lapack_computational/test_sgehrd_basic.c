/* Tests for sgehrd_ - single-precision Hessenberg reduction */
#include "../test_common.h"
#include <math.h>

extern void sgehrd_(const int *n, const int *ilo, const int *ihi, float *A, const int *lda, float *tau, float *work,
                    const int *lwork, int *info);

static void test_sgehrd_basic(void) {
    TEST_SUITE("sgehrd_ basic");

    TEST_CASE("n=0 quick return");
    {
        int n = 0, ilo = 1, ihi = 0, lda = 1, lwork = 1, info = -1;
        float work[1];
        sgehrd_(&n, &ilo, &ihi, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgehrd_: n=0 info");
    }

    TEST_CASE("n=1 trivial already Hessenberg");
    {
        int n = 1, ilo = 1, ihi = 1, lda = 1, lwork = 1, info = -1;
        float A[1] = {5.0F};
        float work[1];
        sgehrd_(&n, &ilo, &ihi, A, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgehrd_: n=1 info");
        ASSERT_EQ_FLT(A[0], 5.0F, 1.0e-6F, "sgehrd_: n=1 diagonal preserved");
    }

    TEST_CASE("workspace query returns positive size");
    {
        int n = 4, ilo = 1, ihi = 4, lda = 4, lwork = -1, info = -1;
        float work[1];
        sgehrd_(&n, &ilo, &ihi, NULL, &lda, NULL, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgehrd_: workspace query info");
        ASSERT_TRUE(work[0] >= 1.0F, "sgehrd_: workspace size >= 1");
    }

    TEST_CASE("3x3 reduction succeeds and preserves trace");
    {
        int n = 3, ilo = 1, ihi = 3, lda = 3, lwork = 64, info = -1;
        /* Column-major: A = [2,1,3; 4,5,6; 1,2,3] */
        float A[9] = {2.0F, 1.0F, 3.0F, 4.0F, 5.0F, 6.0F, 1.0F, 2.0F, 3.0F};
        float trace_before = A[0] + A[4] + A[8]; /* 2+5+3=10 */
        float tau[2];
        float work[64];
        sgehrd_(&n, &ilo, &ihi, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgehrd_: 3x3 info");
        /* Trace is invariant under similarity transform */
        float trace_after = A[0] + A[4] + A[8];
        ASSERT_TRUE(fabsf(trace_after - trace_before) < 1.0e-4F, "sgehrd_: trace preserved");
    }

    TEST_CASE("2x2 stays Hessenberg");
    {
        int n = 2, ilo = 1, ihi = 2, lda = 2, lwork = 64, info = -1;
        float A[4] = {3.0F, 1.0F, 2.0F, 4.0F};
        float tau[1];
        float work[64];
        sgehrd_(&n, &ilo, &ihi, A, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgehrd_: 2x2 info");
    }
}

int main(void) {
    srand(42);
    test_sgehrd_basic();
    print_test_summary("sgehrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
