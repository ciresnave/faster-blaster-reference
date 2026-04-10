/* Deterministic tests for ctgexc_. */
#include "../test_common.h"
#include <math.h>

extern void ctgexc_(int *wantq, int *wantz, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
                    float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *ifst, int *ilst, int *info);

static void test_ctgexc_basic(void) {
    TEST_SUITE("ctgexc_ basic");

    TEST_CASE("Rejects out-of-range ifst");
    {
        int wantq = 0, wantz = 0, n = 2, lda = 2, ldb = 2, ldq = 2, ldz = 2, ifst = 0, ilst = 1, info = 0;
        float _Complex a[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (1.0F * _Complex_I),
                               4.0F + (0.0F * _Complex_I)};
        float _Complex b[4] = {3.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (0.0F * _Complex_I)};
        float _Complex q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        float _Complex z[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        ctgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, &info);
        ASSERT_EQ_INT(-11, info, "ctgexc_ rejects out-of-range ifst");
    }

    TEST_CASE("Leaves matrices unchanged when ifst equals ilst");
    {
        int wantq = 1, wantz = 1, n = 2, lda = 2, ldb = 2, ldq = 2, ldz = 2, ifst = 1, ilst = 1, info = -1;
        float _Complex a[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 2.0F + (1.0F * _Complex_I),
                               4.0F + (0.0F * _Complex_I)};
        float _Complex b[4] = {5.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               6.0F + (0.0F * _Complex_I)};
        float _Complex q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        float _Complex z[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        ctgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, &info);
        ASSERT_EQ_INT(0, info, "ctgexc_ accepts ifst equal to ilst");
        ASSERT_EQ_FLT(1.0F, crealf(a[0]), 1.0e-6F, "ctgexc_ preserves A(1,1) real part when no swap is requested");
        ASSERT_EQ_FLT(0.0F, cimagf(a[0]), 1.0e-6F, "ctgexc_ preserves A(1,1) imag part when no swap is requested");
        ASSERT_EQ_FLT(5.0F, crealf(b[0]), 1.0e-6F, "ctgexc_ preserves B(1,1) when no swap is requested");
        ASSERT_EQ_FLT(1.0F, crealf(q[0]), 1.0e-6F, "ctgexc_ preserves Q identity when no swap is requested");
        ASSERT_EQ_FLT(1.0F, crealf(z[3]), 1.0e-6F, "ctgexc_ preserves Z identity when no swap is requested");
    }

    TEST_CASE("Reorders a 3x3 pair and updates Q and Z");
    {
        int wantq = 1, wantz = 1, n = 3, lda = 3, ldb = 3, ldq = 3, ldz = 3, ifst = 1, ilst = 3, info = -1;
        float _Complex a[9] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               2.0F + (1.0F * _Complex_I), 4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               3.0F - (1.0F * _Complex_I), 5.0F + (2.0F * _Complex_I), 6.0F + (0.0F * _Complex_I)};
        float _Complex b[9] = {7.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 8.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 9.0F + (0.0F * _Complex_I)};
        float _Complex q[9] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float _Complex z[9] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        ctgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, &info);
        ASSERT_EQ_INT(0, info, "ctgexc_ reorders a simple 3x3 pair");
        ASSERT_EQ_FLT(0.0F, cabsf(b[1]), 1.0e-5F, "ctgexc_ keeps B(2,1) zero");
        ASSERT_EQ_FLT(0.0F, cabsf(b[2]), 1.0e-5F, "ctgexc_ keeps B(3,1) zero");
        ASSERT_EQ_FLT(0.0F, cabsf(b[5]), 1.0e-5F, "ctgexc_ keeps B(3,2) zero");
        ASSERT_TRUE(cabsf(q[1]) > 1.0e-4F || cabsf(q[3]) > 1.0e-4F, "ctgexc_ updates Q during reordering");
        ASSERT_TRUE(cabsf(z[1]) > 1.0e-4F || cabsf(z[3]) > 1.0e-4F, "ctgexc_ updates Z during reordering");
    }
}

int main(void) {
    srand(42);
    test_ctgexc_basic();
    print_test_summary("ctgexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
