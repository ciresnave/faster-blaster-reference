#include "../test_common.h"

extern void zlaswp_(int *n, double _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);

static void test_zlaswp_basic_v2(void) {
    TEST_SUITE("zlaswp_ basic v2");

    TEST_CASE("Detects invalid zero INCX and preserves subset range and padding");
    {
        int n = 2;
        int lda = 4;
        int k1 = 1;
        int k2 = 2;
        int incx = 0;
        double _Complex a[8] = {
            __builtin_complex(1.0, 10.0), __builtin_complex(2.0, 20.0),
            __builtin_complex(91.0, 910.0), __builtin_complex(92.0, 920.0),
            __builtin_complex(3.0, 30.0), __builtin_complex(4.0, 40.0),
            __builtin_complex(93.0, 930.0), __builtin_complex(94.0, 940.0),
        };
        int ipiv[2] = {2, 1};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(1.0, creal(a[0]), 1.0e-12, "zlaswp_ invalid zero incx a[0] real");
        ASSERT_EQ_DBL(10.0, cimag(a[0]), 1.0e-12, "zlaswp_ invalid zero incx a[0] imag");
        ASSERT_EQ_DBL(2.0, creal(a[1]), 1.0e-12, "zlaswp_ invalid zero incx a[1] real");
        ASSERT_EQ_DBL(20.0, cimag(a[1]), 1.0e-12, "zlaswp_ invalid zero incx a[1] imag");
        ASSERT_EQ_DBL(3.0, creal(a[4]), 1.0e-12, "zlaswp_ invalid zero incx a[4] real");
        ASSERT_EQ_DBL(30.0, cimag(a[4]), 1.0e-12, "zlaswp_ invalid zero incx a[4] imag");
        ASSERT_EQ_DBL(94.0, creal(a[7]), 1.0e-12, "zlaswp_ invalid zero incx tail real");
        ASSERT_EQ_DBL(940.0, cimag(a[7]), 1.0e-12, "zlaswp_ invalid zero incx tail imag");
        ASSERT_EQ_INT(2, ipiv[0], "zlaswp_ invalid zero incx ipiv0");
        ASSERT_EQ_INT(1, ipiv[1], "zlaswp_ invalid zero incx ipiv1");
    }

    TEST_CASE("Invalid pivot window failure with k2 below k1 preserves padded matrix");
    {
        int n = 3;
        int lda = 5;
        int k1 = 3;
        int k2 = 2;
        int incx = 1;
        double _Complex a[15] = {
            __builtin_complex(1.0, 10.0), __builtin_complex(2.0, 20.0), __builtin_complex(3.0, 30.0),
            __builtin_complex(4.0, 40.0), __builtin_complex(101.0, 1010.0),
            __builtin_complex(5.0, 50.0), __builtin_complex(6.0, 60.0), __builtin_complex(7.0, 70.0),
            __builtin_complex(8.0, 80.0), __builtin_complex(102.0, 1020.0),
            __builtin_complex(9.0, 90.0), __builtin_complex(10.0, 100.0), __builtin_complex(11.0, 110.0),
            __builtin_complex(12.0, 120.0), __builtin_complex(103.0, 1030.0),
        };
        int ipiv[3] = {3, 2, 1};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(1.0, creal(a[0]), 1.0e-12, "zlaswp_ invalid pivot window a00 real");
        ASSERT_EQ_DBL(10.0, cimag(a[0]), 1.0e-12, "zlaswp_ invalid pivot window a00 imag");
        ASSERT_EQ_DBL(3.0, creal(a[2]), 1.0e-12, "zlaswp_ invalid pivot window a20 real");
        ASSERT_EQ_DBL(30.0, cimag(a[2]), 1.0e-12, "zlaswp_ invalid pivot window a20 imag");
        ASSERT_EQ_DBL(103.0, creal(a[14]), 1.0e-12, "zlaswp_ invalid pivot window tail real");
        ASSERT_EQ_DBL(1030.0, cimag(a[14]), 1.0e-12, "zlaswp_ invalid pivot window tail imag");
        ASSERT_EQ_INT(3, ipiv[0], "zlaswp_ invalid pivot window ipiv0");
        ASSERT_EQ_INT(2, ipiv[1], "zlaswp_ invalid pivot window ipiv1");
        ASSERT_EQ_INT(1, ipiv[2], "zlaswp_ invalid pivot window ipiv2");
    }

    TEST_CASE("Negative n failure path preserves matrix and pivot indices");
    {
        int n = -2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        double _Complex a[6] = {
            __builtin_complex(1.0, 10.0), __builtin_complex(2.0, 20.0), __builtin_complex(50.0, 500.0),
            __builtin_complex(3.0, 30.0), __builtin_complex(4.0, 40.0), __builtin_complex(60.0, 600.0),
        };
        int ipiv[2] = {2, 1};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(1.0, creal(a[0]), 1.0e-12, "zlaswp_ negative n a[0] real");
        ASSERT_EQ_DBL(10.0, cimag(a[0]), 1.0e-12, "zlaswp_ negative n a[0] imag");
        ASSERT_EQ_DBL(60.0, creal(a[5]), 1.0e-12, "zlaswp_ negative n tail real");
        ASSERT_EQ_DBL(600.0, cimag(a[5]), 1.0e-12, "zlaswp_ negative n tail imag");
        ASSERT_EQ_INT(2, ipiv[0], "zlaswp_ negative n ipiv0");
        ASSERT_EQ_INT(1, ipiv[1], "zlaswp_ negative n ipiv1");
    }

    TEST_CASE("Boundary n=0 quick return preserves storage and pivots");
    {
        int n = 0;
        int lda = 2;
        int k1 = 1;
        int k2 = 1;
        int incx = 1;
        double _Complex a[4] = {
            __builtin_complex(7.0, 70.0), __builtin_complex(8.0, 80.0),
            __builtin_complex(9.0, 90.0), __builtin_complex(10.0, 100.0),
        };
        int ipiv[1] = {1};

        zlaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_DBL(7.0, creal(a[0]), 1.0e-12, "zlaswp_ boundary n0 a[0] real");
        ASSERT_EQ_DBL(70.0, cimag(a[0]), 1.0e-12, "zlaswp_ boundary n0 a[0] imag");
        ASSERT_EQ_DBL(10.0, creal(a[3]), 1.0e-12, "zlaswp_ boundary n0 tail real");
        ASSERT_EQ_DBL(100.0, cimag(a[3]), 1.0e-12, "zlaswp_ boundary n0 tail imag");
        ASSERT_EQ_INT(1, ipiv[0], "zlaswp_ boundary n0 ipiv0");
    }
}

int main(void) {
    srand(42);
    test_zlaswp_basic_v2();
    print_test_summary("zlaswp_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
