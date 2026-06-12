#include "../test_common.h"

extern void slaswp_(const int *n, float *a, const int *lda, const int *k1, const int *k2, const int *ipiv,
                    const int *incx);

static void test_slaswp_basic_v2(void) {
    TEST_SUITE("slaswp_ basic v2");

    TEST_CASE("Detects invalid zero INCX and preserves subset range and padding");
    {
        int n = 2;
        int lda = 4;
        int k1 = 1;
        int k2 = 2;
        int incx = 0;
        float a[8] = {1.0F, 2.0F, 91.0F, 92.0F, 3.0F, 4.0F, 93.0F, 94.0F};
        int ipiv[2] = {2, 1};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(1.0F, a[0], 1.0e-6F, "slaswp_ invalid zero incx a[0]");
        ASSERT_EQ_FLT(2.0F, a[1], 1.0e-6F, "slaswp_ invalid zero incx a[1]");
        ASSERT_EQ_FLT(91.0F, a[2], 1.0e-6F, "slaswp_ invalid zero incx guard0");
        ASSERT_EQ_FLT(92.0F, a[3], 1.0e-6F, "slaswp_ invalid zero incx guard1");
        ASSERT_EQ_FLT(3.0F, a[4], 1.0e-6F, "slaswp_ invalid zero incx a[4]");
        ASSERT_EQ_FLT(4.0F, a[5], 1.0e-6F, "slaswp_ invalid zero incx a[5]");
        ASSERT_EQ_FLT(94.0F, a[7], 1.0e-6F, "slaswp_ invalid zero incx tail guard");
        ASSERT_EQ_INT(2, ipiv[0], "slaswp_ invalid zero incx ipiv0");
        ASSERT_EQ_INT(1, ipiv[1], "slaswp_ invalid zero incx ipiv1");
    }

    TEST_CASE("Invalid pivot window failure with k2 below k1 preserves padded matrix");
    {
        int n = 3;
        int lda = 5;
        int k1 = 3;
        int k2 = 2;
        int incx = 1;
        float a[15] = {
            1.0F, 2.0F, 3.0F, 4.0F, 101.0F,
            5.0F, 6.0F, 7.0F, 8.0F, 102.0F,
            9.0F, 10.0F, 11.0F, 12.0F, 103.0F,
        };
        int ipiv[3] = {3, 2, 1};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(1.0F, a[0], 1.0e-6F, "slaswp_ invalid pivot window a00");
        ASSERT_EQ_FLT(3.0F, a[2], 1.0e-6F, "slaswp_ invalid pivot window a20");
        ASSERT_EQ_FLT(101.0F, a[4], 1.0e-6F, "slaswp_ invalid pivot window guard0");
        ASSERT_EQ_FLT(7.0F, a[7], 1.0e-6F, "slaswp_ invalid pivot window a21");
        ASSERT_EQ_FLT(10.0F, a[11], 1.0e-6F, "slaswp_ invalid pivot window a12");
        ASSERT_EQ_FLT(103.0F, a[14], 1.0e-6F, "slaswp_ invalid pivot window tail guard");
        ASSERT_EQ_INT(3, ipiv[0], "slaswp_ invalid pivot window ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "slaswp_ invalid pivot window ipiv1");
        ASSERT_EQ_INT(1, ipiv[2], "slaswp_ invalid pivot window ipiv2");
    }

    TEST_CASE("Negative n failure path preserves matrix and pivot indices");
    {
        int n = -2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        float a[6] = {1.0F, 2.0F, 50.0F, 3.0F, 4.0F, 60.0F};
        int ipiv[2] = {2, 1};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(1.0F, a[0], 1.0e-6F, "slaswp_ negative n a[0]");
        ASSERT_EQ_FLT(2.0F, a[1], 1.0e-6F, "slaswp_ negative n a[1]");
        ASSERT_EQ_FLT(3.0F, a[3], 1.0e-6F, "slaswp_ negative n a[3]");
        ASSERT_EQ_FLT(60.0F, a[5], 1.0e-6F, "slaswp_ negative n guard");
        ASSERT_EQ_INT(2, ipiv[0], "slaswp_ negative n ipiv0");
        ASSERT_EQ_INT(1, ipiv[1], "slaswp_ negative n ipiv1");
    }

    TEST_CASE("Boundary n=0 quick return preserves storage and pivots");
    {
        int n = 0;
        int lda = 2;
        int k1 = 1;
        int k2 = 1;
        int incx = 1;
        float a[4] = {7.0F, 8.0F, 9.0F, 10.0F};
        int ipiv[1] = {1};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(7.0F, a[0], 1.0e-6F, "slaswp_ boundary n0 a[0]");
        ASSERT_EQ_FLT(10.0F, a[3], 1.0e-6F, "slaswp_ boundary n0 tail");
        ASSERT_EQ_INT(1, ipiv[0], "slaswp_ boundary n0 ipiv0");
    }
}

int main(void) {
    srand(42);
    test_slaswp_basic_v2();
    print_test_summary("slaswp_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
