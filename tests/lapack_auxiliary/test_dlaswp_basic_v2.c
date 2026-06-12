#include "../test_common.h"

extern void dlaswp_(const int *n, double *a, const int *lda, const int *k1, const int *k2, const int *ipiv,
                    const int *incx);

static void test_dlaswp_basic_v2(void) {
    TEST_SUITE("dlaswp_ basic v2");

    TEST_CASE("Detects invalid zero INCX and preserves subset range and padding");
    {
        int n = 2;
        int lda = 4;
        int k1 = 1;
        int k2 = 2;
        int incx = 0;
        double a[8] = {1.0, 2.0, 91.0, 92.0, 3.0, 4.0, 93.0, 94.0};
        int ipiv[2] = {2, 1};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(1.0, a[0], 1.0e-12, "dlaswp_ invalid zero incx a[0]");
        ASSERT_EQ_DBL(2.0, a[1], 1.0e-12, "dlaswp_ invalid zero incx a[1]");
        ASSERT_EQ_DBL(91.0, a[2], 1.0e-12, "dlaswp_ invalid zero incx guard0");
        ASSERT_EQ_DBL(92.0, a[3], 1.0e-12, "dlaswp_ invalid zero incx guard1");
        ASSERT_EQ_DBL(3.0, a[4], 1.0e-12, "dlaswp_ invalid zero incx a[4]");
        ASSERT_EQ_DBL(4.0, a[5], 1.0e-12, "dlaswp_ invalid zero incx a[5]");
        ASSERT_EQ_DBL(94.0, a[7], 1.0e-12, "dlaswp_ invalid zero incx tail guard");
        ASSERT_EQ_INT(2, ipiv[0], "dlaswp_ invalid zero incx ipiv0");
        ASSERT_EQ_INT(1, ipiv[1], "dlaswp_ invalid zero incx ipiv1");
    }

    TEST_CASE("Invalid pivot window failure with k2 below k1 preserves padded matrix");
    {
        int n = 3;
        int lda = 5;
        int k1 = 3;
        int k2 = 2;
        int incx = 1;
        double a[15] = {
            1.0, 2.0, 3.0, 4.0, 101.0,
            5.0, 6.0, 7.0, 8.0, 102.0,
            9.0, 10.0, 11.0, 12.0, 103.0,
        };
        int ipiv[3] = {3, 2, 1};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(1.0, a[0], 1.0e-12, "dlaswp_ invalid pivot window a00");
        ASSERT_EQ_DBL(3.0, a[2], 1.0e-12, "dlaswp_ invalid pivot window a20");
        ASSERT_EQ_DBL(101.0, a[4], 1.0e-12, "dlaswp_ invalid pivot window guard0");
        ASSERT_EQ_DBL(7.0, a[7], 1.0e-12, "dlaswp_ invalid pivot window a21");
        ASSERT_EQ_DBL(10.0, a[11], 1.0e-12, "dlaswp_ invalid pivot window a12");
        ASSERT_EQ_DBL(103.0, a[14], 1.0e-12, "dlaswp_ invalid pivot window tail guard");
        ASSERT_EQ_INT(3, ipiv[0], "dlaswp_ invalid pivot window ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "dlaswp_ invalid pivot window ipiv1");
        ASSERT_EQ_INT(1, ipiv[2], "dlaswp_ invalid pivot window ipiv2");
    }

    TEST_CASE("Negative n failure path preserves matrix and pivot indices");
    {
        int n = -2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        double a[6] = {1.0, 2.0, 50.0, 3.0, 4.0, 60.0};
        int ipiv[2] = {2, 1};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(1.0, a[0], 1.0e-12, "dlaswp_ negative n a[0]");
        ASSERT_EQ_DBL(2.0, a[1], 1.0e-12, "dlaswp_ negative n a[1]");
        ASSERT_EQ_DBL(3.0, a[3], 1.0e-12, "dlaswp_ negative n a[3]");
        ASSERT_EQ_DBL(60.0, a[5], 1.0e-12, "dlaswp_ negative n guard");
        ASSERT_EQ_INT(2, ipiv[0], "dlaswp_ negative n ipiv0");
        ASSERT_EQ_INT(1, ipiv[1], "dlaswp_ negative n ipiv1");
    }

    TEST_CASE("Boundary n=0 quick return preserves storage and pivots");
    {
        int n = 0;
        int lda = 2;
        int k1 = 1;
        int k2 = 1;
        int incx = 1;
        double a[4] = {7.0, 8.0, 9.0, 10.0};
        int ipiv[1] = {1};

        dlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(7.0, a[0], 1.0e-12, "dlaswp_ boundary n0 a[0]");
        ASSERT_EQ_DBL(10.0, a[3], 1.0e-12, "dlaswp_ boundary n0 tail");
        ASSERT_EQ_INT(1, ipiv[0], "dlaswp_ boundary n0 ipiv0");
    }
}

int main(void) {
    srand(42);
    test_dlaswp_basic_v2();
    print_test_summary("dlaswp_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
