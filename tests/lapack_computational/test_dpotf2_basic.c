/* Test for dpotf2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dpotf2_(const int *m, const int *n, double *A, const int *lda, double *work, const int *lwork, int *info);

static void test_dpotf2_basic(void) {
    TEST_SUITE("dpotf2_ basic");

    TEST_CASE("quick return with n=0 leaves the matrix unchanged");
    {
        int m = 0;
        int n = 0;
        int lda = 1;
        int lwork = 0;
        int info = -1;
        double a[1] = {7.0};
        double work[1] = {9.0};

        dpotf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dpotf2_ quick return succeeds");
        ASSERT_EQ_DBL(a[0], 7.0, 0.0, "dpotf2_ quick return preserves A");
    }

    TEST_CASE("computes a lower Cholesky factorization for a 2x2 SPD matrix");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 0;
        int info = -1;
        double a[4] = {4.0, 2.0, 2.0, 3.0};
        double work[1] = {0.0};

        dpotf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "dpotf2_ SPD case succeeds");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0E-12, "dpotf2_ stores L(0,0)");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0E-12, "dpotf2_ stores L(1,0)");
        ASSERT_EQ_DBL(a[2], 2.0, 0.0, "dpotf2_ leaves upper entry untouched");
        ASSERT_EQ_DBL(a[3], 1.4142135623730951, 1.0E-12, "dpotf2_ stores L(1,1)");
    }

    TEST_CASE("reports the first nonpositive pivot encountered");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int lwork = 0;
        int info = -1;
        double a[4] = {1.0, 2.0, 2.0, 1.0};
        double work[1] = {0.0};

        dpotf2_(&m, &n, a, &lda, work, &lwork, &info);

        ASSERT_EQ_INT(2, info, "dpotf2_ reports the second pivot failure");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0E-12, "dpotf2_ stores the first diagonal before failing");
        ASSERT_EQ_DBL(a[1], 2.0, 1.0E-12, "dpotf2_ updates the first column before failing");
    }
}

int main(void) {
    srand(42);
    test_dpotf2_basic();
    print_test_summary("dpotf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
