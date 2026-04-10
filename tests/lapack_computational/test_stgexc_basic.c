/* Deterministic tests for stgexc_. */
#include "../test_common.h"
#include <math.h>

extern void stgexc_(int *wantq, int *wantz, int *n, float *a, int *lda, float *b, int *ldb, float *q, int *ldq,
                    float *z, int *ldz, int *ifst, int *ilst, float *work, int *lwork, int *info);

static void test_stgexc_basic(void) {
    TEST_SUITE("stgexc_ basic");

    TEST_CASE("Rejects out-of-range ifst");
    {
        int wantq = 0, wantz = 0, n = 2, lda = 2, ldb = 2, ldq = 2, ldz = 2, ifst = 0, ilst = 1, lwork = 8, info = 0;
        float a[4] = {1.0F, 0.0F, 2.0F, 4.0F};
        float b[4] = {3.0F, 0.0F, 0.0F, 5.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float z[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float work[8] = {0.0F};
        stgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, work, &lwork, &info);
        ASSERT_EQ_INT(-11, info, "stgexc_ rejects out-of-range ifst");
    }

    TEST_CASE("Leaves matrices unchanged when ifst equals ilst");
    {
        int wantq = 1, wantz = 1, n = 2, lda = 2, ldb = 2, ldq = 2, ldz = 2, ifst = 1, ilst = 1, lwork = 8, info = -1;
        float a[4] = {1.0F, 0.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 0.0F, 0.0F, 6.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float z[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float work[8] = {0.0F};
        stgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "stgexc_ accepts ifst equal to ilst");
        ASSERT_EQ_FLT(1.0F, a[0], 1.0e-6F, "stgexc_ preserves A(1,1) when no swap is requested");
        ASSERT_EQ_FLT(2.0F, a[2], 1.0e-6F, "stgexc_ preserves A(1,2) when no swap is requested");
        ASSERT_EQ_FLT(4.0F, a[3], 1.0e-6F, "stgexc_ preserves A(2,2) when no swap is requested");
        ASSERT_EQ_FLT(5.0F, b[0], 1.0e-6F, "stgexc_ preserves B(1,1) when no swap is requested");
        ASSERT_EQ_FLT(6.0F, b[3], 1.0e-6F, "stgexc_ preserves B(2,2) when no swap is requested");
        ASSERT_EQ_FLT(1.0F, q[0], 1.0e-6F, "stgexc_ preserves Q identity when no swap is requested");
        ASSERT_EQ_FLT(1.0F, z[3], 1.0e-6F, "stgexc_ preserves Z identity when no swap is requested");
    }

    TEST_CASE("Reorders a 3x3 pair and updates Q and Z");
    {
        int wantq = 1, wantz = 1, n = 3, lda = 3, ldb = 3, ldq = 3, ldz = 3, ifst = 1, ilst = 3, lwork = 12, info = -1;
        float a[9] = {1.0F, 0.0F, 0.0F, 2.0F, 4.0F, 0.0F, 3.0F, 5.0F, 6.0F};
        float b[9] = {7.0F, 0.0F, 0.0F, 0.0F, 8.0F, 0.0F, 0.0F, 0.0F, 9.0F};
        float q[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float z[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        float work[12] = {0.0F};
        stgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "stgexc_ reorders a simple 3x3 pair");
        ASSERT_EQ_FLT(0.0F, fabsf(b[1]), 1.0e-5F, "stgexc_ keeps B(2,1) zero");
        ASSERT_EQ_FLT(0.0F, fabsf(b[2]), 1.0e-5F, "stgexc_ keeps B(3,1) zero");
        ASSERT_EQ_FLT(0.0F, fabsf(b[5]), 1.0e-5F, "stgexc_ keeps B(3,2) zero");
        ASSERT_TRUE(fabsf(q[1]) > 1.0e-4F || fabsf(q[3]) > 1.0e-4F, "stgexc_ updates Q during reordering");
        ASSERT_TRUE(fabsf(z[1]) > 1.0e-4F || fabsf(z[3]) > 1.0e-4F, "stgexc_ updates Z during reordering");
    }
}

int main(void) {
    srand(42);
    test_stgexc_basic();
    print_test_summary("stgexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
