
/* Deterministic tests for zpbsv_. */
#include "../test_common.h"

extern void zpbsv_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
                   int *info);

static double _Complex make_complex_double(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zpbsv_basic(void) {
    TEST_SUITE("zpbsv_ basic");

    TEST_CASE("Solves a 2x2 upper-stored Hermitian positive definite banded system");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int info = -1;
        double _Complex ab[4] = {
            make_complex_double(0.0, 0.0),
            make_complex_double(4.0, 0.0),
            make_complex_double(1.0, -1.0),
            make_complex_double(3.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(5.0, 1.0),
            make_complex_double(6.0, -1.0),
        };

        zpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zpbsv_ returns success");
        ASSERT_EQ_DBL(creal(b[0]), 1.0, 1.0e-12, "zpbsv_ solves x[0].real");
        ASSERT_EQ_DBL(cimag(b[0]), 1.0, 1.0e-12, "zpbsv_ solves x[0].imag");
        ASSERT_EQ_DBL(creal(b[1]), 2.0, 1.0e-12, "zpbsv_ solves x[1].real");
        ASSERT_EQ_DBL(cimag(b[1]), -1.0, 1.0e-12, "zpbsv_ solves x[1].imag");
    }

    TEST_CASE("Reports the first non-positive pivot for a non-HPD banded matrix");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int info = -1;
        double _Complex ab[4] = {
            make_complex_double(0.0, 0.0),
            make_complex_double(1.0, 0.0),
            make_complex_double(2.0, 0.0),
            make_complex_double(1.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(7.0, -2.0),
            make_complex_double(3.0, 1.0),
        };

        zpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "zpbsv_ reports the failing second pivot");
        ASSERT_EQ_DBL(creal(b[0]), 7.0, 0.0, "zpbsv_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_DBL(cimag(b[0]), -2.0, 0.0, "zpbsv_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_DBL(creal(b[1]), 3.0, 0.0, "zpbsv_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_DBL(cimag(b[1]), 1.0, 0.0, "zpbsv_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects an undersized band-storage leading dimension");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 1;
        int ldb = 2;
        int info = 0;
        double _Complex ab[4] = {
            make_complex_double(0.0, 0.0),
            make_complex_double(4.0, 0.0),
            make_complex_double(1.0, -1.0),
            make_complex_double(3.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(123.0, -7.0),
            make_complex_double(5.0, 6.0),
        };

        zpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, -6, "zpbsv_ reports an invalid band-storage leading dimension");
        ASSERT_EQ_DBL(creal(b[0]), 123.0, 0.0, "zpbsv_ leaves B[0].real unchanged on validation failure");
        ASSERT_EQ_DBL(cimag(b[0]), -7.0, 0.0, "zpbsv_ leaves B[0].imag unchanged on validation failure");
        ASSERT_EQ_DBL(creal(b[1]), 5.0, 0.0, "zpbsv_ leaves B[1].real unchanged on validation failure");
        ASSERT_EQ_DBL(cimag(b[1]), 6.0, 0.0, "zpbsv_ leaves B[1].imag unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_zpbsv_basic();
    print_test_summary("zpbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
