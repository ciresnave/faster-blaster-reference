/* Deterministic tests for ztgexc_. */
#include "../test_common.h"
#include <math.h>

extern void ztgexc_(int *wantq, int *wantz, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                    double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *ifst, int *ilst, int *info);

static void test_ztgexc_basic(void) {
    TEST_SUITE("ztgexc_ basic");

    TEST_CASE("Rejects out-of-range ifst");
    {
        int wantq = 0, wantz = 0, n = 2, lda = 2, ldb = 2, ldq = 2, ldz = 2, ifst = 0, ilst = 1, info = 0;
        double _Complex a[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (1.0 * _Complex_I),
                                4.0 + (0.0 * _Complex_I)};
        double _Complex b[4] = {3.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                5.0 + (0.0 * _Complex_I)};
        double _Complex q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        double _Complex z[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        ztgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, &info);
        ASSERT_EQ_INT(-11, info, "ztgexc_ rejects out-of-range ifst");
    }

    TEST_CASE("Leaves matrices unchanged when ifst equals ilst");
    {
        int wantq = 1, wantz = 1, n = 2, lda = 2, ldb = 2, ldq = 2, ldz = 2, ifst = 1, ilst = 1, info = -1;
        double _Complex a[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 2.0 + (1.0 * _Complex_I),
                                4.0 + (0.0 * _Complex_I)};
        double _Complex b[4] = {5.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                6.0 + (0.0 * _Complex_I)};
        double _Complex q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        double _Complex z[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        ztgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, &info);
        ASSERT_EQ_INT(0, info, "ztgexc_ accepts ifst equal to ilst");
        ASSERT_EQ_DBL(1.0, creal(a[0]), 1.0e-12, "ztgexc_ preserves A(1,1) real part when no swap is requested");
        ASSERT_EQ_DBL(0.0, cimag(a[0]), 1.0e-12, "ztgexc_ preserves A(1,1) imag part when no swap is requested");
        ASSERT_EQ_DBL(5.0, creal(b[0]), 1.0e-12, "ztgexc_ preserves B(1,1) when no swap is requested");
        ASSERT_EQ_DBL(1.0, creal(q[0]), 1.0e-12, "ztgexc_ preserves Q identity when no swap is requested");
        ASSERT_EQ_DBL(1.0, creal(z[3]), 1.0e-12, "ztgexc_ preserves Z identity when no swap is requested");
    }

    TEST_CASE("Reorders a 3x3 pair and updates Q and Z");
    {
        int wantq = 1, wantz = 1, n = 3, lda = 3, ldb = 3, ldq = 3, ldz = 3, ifst = 1, ilst = 3, info = -1;
        double _Complex a[9] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                2.0 + (1.0 * _Complex_I), 4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                3.0 - (1.0 * _Complex_I), 5.0 + (2.0 * _Complex_I), 6.0 + (0.0 * _Complex_I)};
        double _Complex b[9] = {7.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 8.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 9.0 + (0.0 * _Complex_I)};
        double _Complex q[9] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double _Complex z[9] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        ztgexc_(&wantq, &wantz, &n, a, &lda, b, &ldb, q, &ldq, z, &ldz, &ifst, &ilst, &info);
        ASSERT_EQ_INT(0, info, "ztgexc_ reorders a simple 3x3 pair");
        ASSERT_EQ_DBL(0.0, cabs(b[1]), 1.0e-12, "ztgexc_ keeps B(2,1) zero");
        ASSERT_EQ_DBL(0.0, cabs(b[2]), 1.0e-12, "ztgexc_ keeps B(3,1) zero");
        ASSERT_EQ_DBL(0.0, cabs(b[5]), 1.0e-12, "ztgexc_ keeps B(3,2) zero");
        ASSERT_TRUE(cabs(q[1]) > 1.0e-8 || cabs(q[3]) > 1.0e-8, "ztgexc_ updates Q during reordering");
        ASSERT_TRUE(cabs(z[1]) > 1.0e-8 || cabs(z[3]) > 1.0e-8, "ztgexc_ updates Z during reordering");
    }
}

int main(void) {
    srand(42);
    test_ztgexc_basic();
    print_test_summary("ztgexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
