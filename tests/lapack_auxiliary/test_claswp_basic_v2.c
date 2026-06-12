#include "../test_common.h"

extern void claswp_(int *n, float _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);

static void test_claswp_basic_v2(void) {
    TEST_SUITE("claswp_ basic v2");

    TEST_CASE("Detects invalid zero INCX and preserves subset range and padding");
    {
        int n = 2;
        int lda = 4;
        int k1 = 1;
        int k2 = 2;
        int incx = 0;
        float _Complex a[8] = {
            __builtin_complex(1.0F, 10.0F), __builtin_complex(2.0F, 20.0F),
            __builtin_complex(91.0F, 910.0F), __builtin_complex(92.0F, 920.0F),
            __builtin_complex(3.0F, 30.0F), __builtin_complex(4.0F, 40.0F),
            __builtin_complex(93.0F, 930.0F), __builtin_complex(94.0F, 940.0F),
        };
        int ipiv[2] = {2, 1};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(1.0F, crealf(a[0]), 1.0e-6F, "claswp_ invalid zero incx a[0] real");
        ASSERT_EQ_FLT(10.0F, cimagf(a[0]), 1.0e-6F, "claswp_ invalid zero incx a[0] imag");
        ASSERT_EQ_FLT(2.0F, crealf(a[1]), 1.0e-6F, "claswp_ invalid zero incx a[1] real");
        ASSERT_EQ_FLT(20.0F, cimagf(a[1]), 1.0e-6F, "claswp_ invalid zero incx a[1] imag");
        ASSERT_EQ_FLT(3.0F, crealf(a[4]), 1.0e-6F, "claswp_ invalid zero incx a[4] real");
        ASSERT_EQ_FLT(30.0F, cimagf(a[4]), 1.0e-6F, "claswp_ invalid zero incx a[4] imag");
        ASSERT_EQ_FLT(94.0F, crealf(a[7]), 1.0e-6F, "claswp_ invalid zero incx tail real");
        ASSERT_EQ_FLT(940.0F, cimagf(a[7]), 1.0e-6F, "claswp_ invalid zero incx tail imag");
        ASSERT_EQ_INT(2, ipiv[0], "claswp_ invalid zero incx ipiv0");
        ASSERT_EQ_INT(1, ipiv[1], "claswp_ invalid zero incx ipiv1");
    }

    TEST_CASE("Invalid pivot window failure with k2 below k1 preserves padded matrix");
    {
        int n = 3;
        int lda = 5;
        int k1 = 3;
        int k2 = 2;
        int incx = 1;
        float _Complex a[15] = {
            __builtin_complex(1.0F, 10.0F), __builtin_complex(2.0F, 20.0F), __builtin_complex(3.0F, 30.0F),
            __builtin_complex(4.0F, 40.0F), __builtin_complex(101.0F, 1010.0F),
            __builtin_complex(5.0F, 50.0F), __builtin_complex(6.0F, 60.0F), __builtin_complex(7.0F, 70.0F),
            __builtin_complex(8.0F, 80.0F), __builtin_complex(102.0F, 1020.0F),
            __builtin_complex(9.0F, 90.0F), __builtin_complex(10.0F, 100.0F), __builtin_complex(11.0F, 110.0F),
            __builtin_complex(12.0F, 120.0F), __builtin_complex(103.0F, 1030.0F),
        };
        int ipiv[3] = {3, 2, 1};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(1.0F, crealf(a[0]), 1.0e-6F, "claswp_ invalid pivot window a00 real");
        ASSERT_EQ_FLT(10.0F, cimagf(a[0]), 1.0e-6F, "claswp_ invalid pivot window a00 imag");
        ASSERT_EQ_FLT(3.0F, crealf(a[2]), 1.0e-6F, "claswp_ invalid pivot window a20 real");
        ASSERT_EQ_FLT(30.0F, cimagf(a[2]), 1.0e-6F, "claswp_ invalid pivot window a20 imag");
        ASSERT_EQ_FLT(103.0F, crealf(a[14]), 1.0e-6F, "claswp_ invalid pivot window tail real");
        ASSERT_EQ_FLT(1030.0F, cimagf(a[14]), 1.0e-6F, "claswp_ invalid pivot window tail imag");
        ASSERT_EQ_INT(3, ipiv[0], "claswp_ invalid pivot window ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "claswp_ invalid pivot window ipiv1");
        ASSERT_EQ_INT(1, ipiv[2], "claswp_ invalid pivot window ipiv2");
    }

    TEST_CASE("Negative n failure path preserves matrix and pivot indices");
    {
        int n = -2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        float _Complex a[6] = {
            __builtin_complex(1.0F, 10.0F), __builtin_complex(2.0F, 20.0F), __builtin_complex(50.0F, 500.0F),
            __builtin_complex(3.0F, 30.0F), __builtin_complex(4.0F, 40.0F), __builtin_complex(60.0F, 600.0F),
        };
        int ipiv[2] = {2, 1};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(1.0F, crealf(a[0]), 1.0e-6F, "claswp_ negative n a[0] real");
        ASSERT_EQ_FLT(10.0F, cimagf(a[0]), 1.0e-6F, "claswp_ negative n a[0] imag");
        ASSERT_EQ_FLT(60.0F, crealf(a[5]), 1.0e-6F, "claswp_ negative n tail real");
        ASSERT_EQ_FLT(600.0F, cimagf(a[5]), 1.0e-6F, "claswp_ negative n tail imag");
        ASSERT_EQ_INT(2, ipiv[0], "claswp_ negative n ipiv0");
        ASSERT_EQ_INT(1, ipiv[1], "claswp_ negative n ipiv1");
    }

    TEST_CASE("Boundary n=0 quick return preserves storage and pivots");
    {
        int n = 0;
        int lda = 2;
        int k1 = 1;
        int k2 = 1;
        int incx = 1;
        float _Complex a[4] = {
            __builtin_complex(7.0F, 70.0F), __builtin_complex(8.0F, 80.0F),
            __builtin_complex(9.0F, 90.0F), __builtin_complex(10.0F, 100.0F),
        };
        int ipiv[1] = {1};

        claswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(7.0F, crealf(a[0]), 1.0e-6F, "claswp_ boundary n0 a[0] real");
        ASSERT_EQ_FLT(70.0F, cimagf(a[0]), 1.0e-6F, "claswp_ boundary n0 a[0] imag");
        ASSERT_EQ_FLT(10.0F, crealf(a[3]), 1.0e-6F, "claswp_ boundary n0 tail real");
        ASSERT_EQ_FLT(100.0F, cimagf(a[3]), 1.0e-6F, "claswp_ boundary n0 tail imag");
        ASSERT_EQ_INT(1, ipiv[0], "claswp_ boundary n0 ipiv0");
    }
}

int main(void) {
    srand(42);
    test_claswp_basic_v2();
    print_test_summary("claswp_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
