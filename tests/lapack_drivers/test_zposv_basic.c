
/* Deterministic tests for zposv_. */
#include "../test_common.h"

extern void zposv_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                   int *info);

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void fill_hpd_lower(double _Complex *a) {
    a[0] = make_complex_double(4.0, 0.0);
    a[1] = make_complex_double(1.0, 1.0);
    a[2] = make_complex_double(0.0, 0.0);
    a[3] = make_complex_double(5.0, 0.0);
}

static void test_zposv_basic(void) {
    TEST_SUITE("zposv_ basic");

    TEST_CASE("Solves a 2x2 Hermitian positive definite system");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        double _Complex a[4];
        double _Complex b[2] = {
            make_complex_double(5.0, 1.0),
            make_complex_double(10.0, -3.0),
        };

        fill_hpd_lower(a);
        zposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "zposv_ returns success");
        ASSERT_EQ_DBL(__real__ b[0], 1.0, 1.0e-12, "zposv_ solves x[0].real");
        ASSERT_EQ_DBL(__imag__ b[0], 1.0, 1.0e-12, "zposv_ solves x[0].imag");
        ASSERT_EQ_DBL(__real__ b[1], 2.0, 1.0e-12, "zposv_ solves x[1].real");
        ASSERT_EQ_DBL(__imag__ b[1], -1.0, 1.0e-12, "zposv_ solves x[1].imag");
    }

    TEST_CASE("Reports a non-HPD matrix during Cholesky factorization");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        double _Complex a[4] = {
            make_complex_double(1.0, 0.0),
            make_complex_double(2.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(1.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(7.0, -2.0),
            make_complex_double(3.0, 1.0),
        };

        zposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "zposv_ reports the failing second pivot");
        ASSERT_EQ_DBL(__real__ b[0], 7.0, 0.0, "zposv_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_DBL(__imag__ b[0], -2.0, 0.0, "zposv_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_DBL(__real__ b[1], 3.0, 0.0, "zposv_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_DBL(__imag__ b[1], 1.0, 0.0, "zposv_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 1;
        int info = 0;
        double _Complex a[4];
        double _Complex b[2] = {
            make_complex_double(123.0, -4.0),
            make_complex_double(7.0, 2.0),
        };

        fill_hpd_lower(a);
        zposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "zposv_ reports an invalid leading dimension");
        ASSERT_EQ_DBL(__real__ b[0], 123.0, 0.0, "zposv_ leaves B[0].real unchanged on error");
        ASSERT_EQ_DBL(__imag__ b[0], -4.0, 0.0, "zposv_ leaves B[0].imag unchanged on error");
        ASSERT_EQ_DBL(__real__ b[1], 7.0, 0.0, "zposv_ leaves B[1].real unchanged on error");
        ASSERT_EQ_DBL(__imag__ b[1], 2.0, 0.0, "zposv_ leaves B[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zposv_basic();
    print_test_summary("zposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
