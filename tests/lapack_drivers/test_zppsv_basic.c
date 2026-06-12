
/* Deterministic tests for zppsv_. */
#include "../test_common.h"

extern void zppsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);

static double _Complex make_complex_double(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zppsv_basic(void) {
    TEST_SUITE("zppsv_ basic");

    TEST_CASE("Solves a 2x2 upper-packed Hermitian positive definite system");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double _Complex ap[3] = {
            make_complex_double(4.0, 0.0),
            make_complex_double(1.0, -1.0),
            make_complex_double(3.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(5.0, 1.0),
            make_complex_double(6.0, -1.0),
        };

        zppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zppsv_ returns success");
        ASSERT_EQ_DBL(creal(b[0]), 1.0, 1.0e-12, "zppsv_ solves x[0].real");
        ASSERT_EQ_DBL(cimag(b[0]), 1.0, 1.0e-12, "zppsv_ solves x[0].imag");
        ASSERT_EQ_DBL(creal(b[1]), 2.0, 1.0e-12, "zppsv_ solves x[1].real");
        ASSERT_EQ_DBL(cimag(b[1]), -1.0, 1.0e-12, "zppsv_ solves x[1].imag");
    }

    TEST_CASE("Reports the first non-positive pivot for a non-HPD packed matrix");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double _Complex ap[3] = {
            make_complex_double(1.0, 0.0),
            make_complex_double(2.0, 0.0),
            make_complex_double(1.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(7.0, -2.0),
            make_complex_double(3.0, 1.0),
        };

        zppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "zppsv_ reports the failing second pivot");
        ASSERT_EQ_DBL(creal(b[0]), 7.0, 0.0, "zppsv_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_DBL(cimag(b[0]), -2.0, 0.0, "zppsv_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_DBL(creal(b[1]), 3.0, 0.0, "zppsv_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_DBL(cimag(b[1]), 1.0, 0.0, "zppsv_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        double _Complex ap[3] = {
            make_complex_double(4.0, 0.0),
            make_complex_double(1.0, -1.0),
            make_complex_double(3.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(123.0, -7.0),
            make_complex_double(5.0, 6.0),
        };

        zppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, -6, "zppsv_ reports an invalid RHS leading dimension");
        ASSERT_EQ_DBL(creal(b[0]), 123.0, 0.0, "zppsv_ leaves B[0].real unchanged on validation failure");
        ASSERT_EQ_DBL(cimag(b[0]), -7.0, 0.0, "zppsv_ leaves B[0].imag unchanged on validation failure");
        ASSERT_EQ_DBL(creal(b[1]), 5.0, 0.0, "zppsv_ leaves B[1].real unchanged on validation failure");
        ASSERT_EQ_DBL(cimag(b[1]), 6.0, 0.0, "zppsv_ leaves B[1].imag unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_zppsv_basic();
    print_test_summary("zppsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
