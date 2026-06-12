/* Test for zlacrm_ */
#include "../test_common.h"
#include <stdio.h>

extern void zlacrm_(int *m, int *n, double _Complex *a, int *lda, double *b, int *ldb, double _Complex *c, int *ldc);

static double _Complex make_complex(double re, double im) {
    double _Complex z;
    __real__ z = re;
    __imag__ z = im;
    return z;
}

static void test_zlacrm_basic(void) {
    TEST_SUITE("zlacrm_ basic");

    TEST_CASE("Multiplies a 2x2 complex matrix by a real matrix");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldc = 2;
        double _Complex a[4] = {
            make_complex(1.0, 2.0),
            make_complex(5.0, 6.0),
            make_complex(3.0, 4.0),
            make_complex(7.0, 8.0),
        };
        double b[4] = {2.0, 1.0, 0.0, -1.0};
        double _Complex c[4] = {0.0, 0.0, 0.0, 0.0};

        zlacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);

        ASSERT_EQ_DBL(creal(c[0]), 5.0, 1.0e-12, "c(1,1) real");
        ASSERT_EQ_DBL(cimag(c[0]), 8.0, 1.0e-12, "c(1,1) imag");
        ASSERT_EQ_DBL(creal(c[1]), 17.0, 1.0e-12, "c(2,1) real");
        ASSERT_EQ_DBL(cimag(c[1]), 20.0, 1.0e-12, "c(2,1) imag");
        ASSERT_EQ_DBL(creal(c[2]), -3.0, 1.0e-12, "c(1,2) real");
        ASSERT_EQ_DBL(cimag(c[2]), -4.0, 1.0e-12, "c(1,2) imag");
        ASSERT_EQ_DBL(creal(c[3]), -7.0, 1.0e-12, "c(2,2) real");
        ASSERT_EQ_DBL(cimag(c[3]), -8.0, 1.0e-12, "c(2,2) imag");
    }

    TEST_CASE("Honors leading dimensions and preserves padding");
    {
        int m = 1;
        int n = 2;
        int lda = 1;
        int ldb = 3;
        int ldc = 2;
        double _Complex a[2] = {make_complex(1.0, 1.0), make_complex(2.0, -1.0)};
        double b[6] = {2.0, 3.0, 99.0, 1.0, -2.0, 88.0};
        double _Complex c[4] = {
            make_complex(0.0, 0.0),
            make_complex(77.0, 5.0),
            make_complex(0.0, 0.0),
            make_complex(-11.0, 4.0),
        };

        zlacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);

        ASSERT_EQ_DBL(creal(c[0]), 8.0, 1.0e-12, "strided c(1,1) real");
        ASSERT_EQ_DBL(cimag(c[0]), -1.0, 1.0e-12, "strided c(1,1) imag");
        ASSERT_EQ_DBL(creal(c[2]), -3.0, 1.0e-12, "strided c(1,2) real");
        ASSERT_EQ_DBL(cimag(c[2]), 3.0, 1.0e-12, "strided c(1,2) imag");
        ASSERT_EQ_DBL(creal(c[1]), 77.0, 1.0e-12, "padding row 1 real");
        ASSERT_EQ_DBL(cimag(c[1]), 5.0, 1.0e-12, "padding row 1 imag");
        ASSERT_EQ_DBL(creal(c[3]), -11.0, 1.0e-12, "padding row 2 real");
        ASSERT_EQ_DBL(cimag(c[3]), 4.0, 1.0e-12, "padding row 2 imag");
    }

    TEST_CASE("Quick return leaves output unchanged when n=0");
    {
        int m = 2;
        int n = 0;
        int lda = 2;
        int ldb = 1;
        int ldc = 2;
        double _Complex a[2] = {make_complex(1.0, 0.0), make_complex(2.0, 0.0)};
        double b[1] = {0.0};
        double _Complex c[2] = {make_complex(9.0, -2.0), make_complex(-1.0, 3.0)};

        zlacrm_(&m, &n, a, &lda, b, &ldb, c, &ldc);

        ASSERT_EQ_DBL(creal(c[0]), 9.0, 1.0e-12, "quick return c(1) real");
        ASSERT_EQ_DBL(cimag(c[0]), -2.0, 1.0e-12, "quick return c(1) imag");
        ASSERT_EQ_DBL(creal(c[1]), -1.0, 1.0e-12, "quick return c(2) real");
        ASSERT_EQ_DBL(cimag(c[1]), 3.0, 1.0e-12, "quick return c(2) imag");
    }
}

int main(void) {
    srand(42);
    test_zlacrm_basic();
    print_test_summary("zlacrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
