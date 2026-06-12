/* Deterministic tests for zcher1_. */
#include "../test_common.h"

extern void zcher1_(char *uplo, int *n, double *alpha, double _Complex *x, int *incx, double _Complex *a, int *lda);

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zcher1_basic(void) {
    TEST_SUITE("zcher1_ basic");

    TEST_CASE("n=0 is a no-op");
    {
        char uplo = 'U';
        int n = 0;
        double alpha = 2.0;
        int incx = 1;
        int lda = 1;
        double _Complex x[1] = {make_zc(1.0, 1.0)};
        double _Complex a[1] = {make_zc(3.0, 4.0)};

        zcher1_(&uplo, &n, &alpha, x, &incx, a, &lda);

        ASSERT_EQ_DBL(__real__ a[0], 3.0, 1.0E-12, "zcher1 leaves matrix real part unchanged when n=0");
        ASSERT_EQ_DBL(__imag__ a[0], 4.0, 1.0E-12, "zcher1 leaves matrix imaginary part unchanged when n=0");
    }

    TEST_CASE("alpha=0 is a no-op");
    {
        char uplo = 'U';
        int n = 1;
        double alpha = 0.0;
        int incx = 1;
        int lda = 1;
        double _Complex x[1] = {make_zc(1.0, -1.0)};
        double _Complex a[1] = {make_zc(2.0, 0.5)};

        zcher1_(&uplo, &n, &alpha, x, &incx, a, &lda);

        ASSERT_EQ_DBL(__real__ a[0], 2.0, 1.0E-12, "zcher1 leaves matrix real part unchanged when alpha=0");
        ASSERT_EQ_DBL(__imag__ a[0], 0.5, 1.0E-12, "zcher1 leaves matrix imaginary part unchanged when alpha=0");
    }

    TEST_CASE("2x2 upper-triangular Hermitian update");
    {
        char uplo = 'U';
        int n = 2;
        double alpha = 2.0;
        int incx = 1;
        int lda = 2;
        double _Complex x[2] = {make_zc(1.0, 1.0), make_zc(2.0, -1.0)};
        double _Complex a[4] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0)};

        zcher1_(&uplo, &n, &alpha, x, &incx, a, &lda);

        ASSERT_EQ_DBL(__real__ a[0], 4.0, 1.0E-12, "zcher1 updates A(0,0) real part");
        ASSERT_EQ_DBL(__imag__ a[0], 0.0, 1.0E-12, "zcher1 keeps A(0,0) imaginary part zero");
        ASSERT_EQ_DBL(__real__ a[2], 2.0, 1.0E-12, "zcher1 updates A(0,1) real part");
        ASSERT_EQ_DBL(__imag__ a[2], 6.0, 1.0E-12, "zcher1 updates A(0,1) imaginary part");
        ASSERT_EQ_DBL(__real__ a[3], 10.0, 1.0E-12, "zcher1 updates A(1,1) real part");
        ASSERT_EQ_DBL(__imag__ a[3], 0.0, 1.0E-12, "zcher1 keeps A(1,1) imaginary part zero");
        ASSERT_EQ_DBL(__real__ a[1], 0.0, 1.0E-12, "zcher1 does not touch unstored lower entry real part");
        ASSERT_EQ_DBL(__imag__ a[1], 0.0, 1.0E-12, "zcher1 does not touch unstored lower entry imaginary part");
    }
}

int main(void) {
    test_zcher1_basic();
    print_test_summary("zcher1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
