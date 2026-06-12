
/* Deterministic tests for zptsv_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value;

    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_zptsv_basic(void) {
    TEST_SUITE("zptsv_ basic");

    TEST_CASE("Solves a 2x2 complex Hermitian positive definite tridiagonal system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {make_complex_double(1.0, 1.0)};
        double _Complex b[2] = {
            make_complex_double(5.0, 1.0),
            make_complex_double(10.0, -3.0),
        };

        zptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zptsv_ returns success");
        ASSERT_EQ_DBL(__real__(b[0]), 1.0, 1.0e-12, "zptsv_ solves x[0].real");
        ASSERT_EQ_DBL(__imag__(b[0]), 1.0, 1.0e-12, "zptsv_ solves x[0].imag");
        ASSERT_EQ_DBL(__real__(b[1]), 2.0, 1.0e-12, "zptsv_ solves x[1].real");
        ASSERT_EQ_DBL(__imag__(b[1]), -1.0, 1.0e-12, "zptsv_ solves x[1].imag");
    }

    TEST_CASE("Reports the first non-positive pivot in a non-HPD system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double d[2] = {1.0, 1.0};
        double _Complex e[1] = {make_complex_double(2.0, 0.0)};
        double _Complex b[2] = {
            make_complex_double(7.0, -2.0),
            make_complex_double(3.0, 1.0),
        };

        zptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "zptsv_ reports the failing second pivot");
        ASSERT_EQ_DBL(__real__(b[0]), 7.0, 0.0, "zptsv_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_DBL(__imag__(b[0]), -2.0, 0.0, "zptsv_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_DBL(__real__(b[1]), 3.0, 0.0, "zptsv_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_DBL(__imag__(b[1]), 1.0, 0.0, "zptsv_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {make_complex_double(1.0, 1.0)};
        double _Complex b[2] = {
            make_complex_double(123.0, -4.0),
            make_complex_double(7.0, 2.0),
        };

        zptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, -6, "zptsv_ reports an invalid leading dimension");
        ASSERT_EQ_DBL(__real__(b[0]), 123.0, 0.0, "zptsv_ leaves B[0].real unchanged on error");
        ASSERT_EQ_DBL(__imag__(b[0]), -4.0, 0.0, "zptsv_ leaves B[0].imag unchanged on error");
        ASSERT_EQ_DBL(__real__(b[1]), 7.0, 0.0, "zptsv_ leaves B[1].real unchanged on error");
        ASSERT_EQ_DBL(__imag__(b[1]), 2.0, 0.0, "zptsv_ leaves B[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zptsv_basic();
    print_test_summary("zptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
