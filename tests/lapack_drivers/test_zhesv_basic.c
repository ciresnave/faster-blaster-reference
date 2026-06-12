/* Deterministic tests for zhesv_. */
#include "../test_common.h"

extern void zhesv_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
                   double _Complex *work, int *lwork, int *info);

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_zhesv_basic(void) {
    TEST_SUITE("zhesv_ basic");

    TEST_CASE("Solves a 2x2 diagonal Hermitian indefinite system");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int lwork = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {
            make_complex_double(2.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(-1.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(2.0, 2.0),
            make_complex_double(2.0, -3.0),
        };
        double _Complex work[2] = {0};

        zhesv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zhesv_ returns success");
        ASSERT_EQ_INT(ipiv[0], 1, "zhesv_ keeps the first pivot in place");
        ASSERT_EQ_INT(ipiv[1], 2, "zhesv_ keeps the second pivot in place");
        ASSERT_EQ_DBL(__real__ b[0], 1.0, 1.0e-12, "zhesv_ solves b[0].real");
        ASSERT_EQ_DBL(__imag__ b[0], 1.0, 1.0e-12, "zhesv_ solves b[0].imag");
        ASSERT_EQ_DBL(__real__ b[1], -2.0, 1.0e-12, "zhesv_ solves b[1].real");
        ASSERT_EQ_DBL(__imag__ b[1], 3.0, 1.0e-12, "zhesv_ solves b[1].imag");
    }

    TEST_CASE("Reports a singular factorization failure");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex a[1] = {make_complex_double(0.0, 0.0)};
        double _Complex b[1] = {make_complex_double(7.0, -2.0)};
        double _Complex work[1] = {0};

        zhesv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, 1, "zhesv_ reports the failing first pivot");
        ASSERT_EQ_DBL(__real__ b[0], 7.0, 0.0, "zhesv_ leaves B.real unchanged on factorization failure");
        ASSERT_EQ_DBL(__imag__ b[0], -2.0, 0.0, "zhesv_ leaves B.imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 1;
        int lwork = 2;
        int info = 0;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {
            make_complex_double(2.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(-1.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(123.0, -7.0),
            make_complex_double(5.0, 6.0),
        };
        double _Complex work[2] = {0};

        zhesv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);

        ASSERT_EQ_INT(info, -8, "zhesv_ reports an invalid leading dimension for B");
        ASSERT_EQ_DBL(__real__ b[0], 123.0, 0.0, "zhesv_ leaves B[0].real unchanged on error");
        ASSERT_EQ_DBL(__imag__ b[0], -7.0, 0.0, "zhesv_ leaves B[0].imag unchanged on error");
        ASSERT_EQ_DBL(__real__ b[1], 5.0, 0.0, "zhesv_ leaves B[1].real unchanged on error");
        ASSERT_EQ_DBL(__imag__ b[1], 6.0, 0.0, "zhesv_ leaves B[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zhesv_basic();
    print_test_summary("zhesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
