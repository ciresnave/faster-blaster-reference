/* Deterministic tests for dtgexc_. */
#include "../test_common.h"
#include <math.h>

extern void dtgexc_(int *wantq, int *wantz, int *n, double *a, int *lda, double *b, int *ldb, double *q, int *ldq,
                    double *z, int *ldz, int *ifst, int *ilst, double *work, int *lwork, int *info);

static void test_dtgexc_basic(void) {
    TEST_SUITE("dtgexc_ basic");

    TEST_CASE("Rejects out-of-range ifst");
    {
        int wantq = 0, wantz = 0, n = 2, lda = 2, ldb = 2, ldq = 2, ldz = 2, ifst = 0, ilst = 1, lwork = 8, info = 0;
        double a[4] = {1.0, 0.0, 2.0, 4.0};
        double b[4] = {3.0, 0.0, 0.0, 5.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        double z[4] = {1.0, 0.0, 0.0, 1.0};
        double work[8] = {0.0};
        dtgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, work, &lwork, &info);
        ASSERT_EQ_INT(-11, info, "dtgexc_ rejects out-of-range ifst");
    }

    TEST_CASE("Leaves matrices unchanged when ifst equals ilst");
    {
        int wantq = 1, wantz = 1, n = 2, lda = 2, ldb = 2, ldq = 2, ldz = 2, ifst = 1, ilst = 1, lwork = 8, info = -1;
        double a[4] = {1.0, 0.0, 2.0, 4.0};
        double b[4] = {5.0, 0.0, 0.0, 6.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        double z[4] = {1.0, 0.0, 0.0, 1.0};
        double work[8] = {0.0};
        dtgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dtgexc_ accepts ifst equal to ilst");
        ASSERT_EQ_DBL(1.0, a[0], 1.0e-12, "dtgexc_ preserves A(1,1) when no swap is requested");
        ASSERT_EQ_DBL(2.0, a[2], 1.0e-12, "dtgexc_ preserves A(1,2) when no swap is requested");
        ASSERT_EQ_DBL(4.0, a[3], 1.0e-12, "dtgexc_ preserves A(2,2) when no swap is requested");
        ASSERT_EQ_DBL(5.0, b[0], 1.0e-12, "dtgexc_ preserves B(1,1) when no swap is requested");
        ASSERT_EQ_DBL(6.0, b[3], 1.0e-12, "dtgexc_ preserves B(2,2) when no swap is requested");
        ASSERT_EQ_DBL(1.0, q[0], 1.0e-12, "dtgexc_ preserves Q identity when no swap is requested");
        ASSERT_EQ_DBL(1.0, z[3], 1.0e-12, "dtgexc_ preserves Z identity when no swap is requested");
    }

    TEST_CASE("Reorders a 3x3 pair and updates Q and Z");
    {
        int wantq = 1, wantz = 1, n = 3, lda = 3, ldb = 3, ldq = 3, ldz = 3, ifst = 1, ilst = 3, lwork = 12, info = -1;
        double a[9] = {1.0, 0.0, 0.0, 2.0, 4.0, 0.0, 3.0, 5.0, 6.0};
        double b[9] = {7.0, 0.0, 0.0, 0.0, 8.0, 0.0, 0.0, 0.0, 9.0};
        double q[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double z[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double work[12] = {0.0};
        dtgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dtgexc_ reorders a simple 3x3 pair");
        ASSERT_EQ_DBL(0.0, fabs(b[1]), 1.0e-12, "dtgexc_ keeps B(2,1) zero");
        ASSERT_EQ_DBL(0.0, fabs(b[2]), 1.0e-12, "dtgexc_ keeps B(3,1) zero");
        ASSERT_EQ_DBL(0.0, fabs(b[5]), 1.0e-12, "dtgexc_ keeps B(3,2) zero");
        ASSERT_TRUE(fabs(q[1]) > 1.0e-8 || fabs(q[3]) > 1.0e-8, "dtgexc_ updates Q during reordering");
        ASSERT_TRUE(fabs(z[1]) > 1.0e-8 || fabs(z[3]) > 1.0e-8, "dtgexc_ updates Z during reordering");
    }
}

int main(void) {
    srand(42);
    test_dtgexc_basic();
    print_test_summary("dtgexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
