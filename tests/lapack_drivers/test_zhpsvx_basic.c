/* Deterministic tests for zhpsvx_. */
#include "../test_common.h"

extern void zhpsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
                    double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
                    double *berr, double _Complex *work, double *rwork, int *info);
extern void zhptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_zhpsvx_basic(void) {
    TEST_SUITE("zhpsvx_ basic");

    TEST_CASE("Solves a 2x2 packed Hermitian indefinite system with expert outputs");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex ap[3] = {
            make_complex_double(2.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(-1.0, 0.0),
        };
        double _Complex afp[3] = {0};
        double _Complex b[2] = {
            make_complex_double(2.0, 2.0),
            make_complex_double(2.0, -3.0),
        };
        double _Complex x[2] = {0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[4] = {0};
        double rwork[2] = {0.0, 0.0};

        zhpsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zhpsvx_ returns success");
        ASSERT_EQ_DBL(__real__ x[0], 1.0, 1.0e-12, "zhpsvx_ solves x[0].real");
        ASSERT_EQ_DBL(__imag__ x[0], 1.0, 1.0e-12, "zhpsvx_ solves x[0].imag");
        ASSERT_EQ_DBL(__real__ x[1], -2.0, 1.0e-12, "zhpsvx_ solves x[1].real");
        ASSERT_EQ_DBL(__imag__ x[1], 3.0, 1.0e-12, "zhpsvx_ solves x[1].imag");
        ASSERT_EQ_DBL(__real__ b[0], 2.0, 0.0, "zhpsvx_ leaves B[0].real unchanged");
        ASSERT_EQ_DBL(__imag__ b[0], 2.0, 0.0, "zhpsvx_ leaves B[0].imag unchanged");
        ASSERT_TRUE(rcond > 0.0, "zhpsvx_ reports a positive reciprocal condition estimate");
        ASSERT_EQ_DBL(ferr[0], 0.0, 0.0, "zhpsvx_ reports zero forward error in the reduced path");
        ASSERT_EQ_DBL(berr[0], 0.0, 0.0, "zhpsvx_ reports zero backward error in the reduced path");
    }

    TEST_CASE("Reuses a caller-supplied packed factorization");
    {
        char fact = 'F';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int factor_info = -1;
        int ipiv[2] = {0, 0};
        double _Complex ap[3] = {
            make_complex_double(2.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(-1.0, 0.0),
        };
        double _Complex afp[3] = {
            make_complex_double(2.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(-1.0, 0.0),
        };
        double _Complex b[2] = {
            make_complex_double(4.0, -2.0),
            make_complex_double(-1.0, 6.0),
        };
        double _Complex x[2] = {0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[4] = {0};
        double rwork[2] = {0.0, 0.0};

        zhptrf_(&uplo, &n, afp, ipiv, &factor_info);
        ASSERT_EQ_INT(factor_info, 0, "zhptrf_ produces the reusable packed factorization");

        zhpsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zhpsvx_ accepts a caller-supplied factorization");
        ASSERT_EQ_DBL(__real__ x[0], 2.0, 1.0e-12, "zhpsvx_ solves reused x[0].real");
        ASSERT_EQ_DBL(__imag__ x[0], -1.0, 1.0e-12, "zhpsvx_ solves reused x[0].imag");
        ASSERT_EQ_DBL(__real__ x[1], 1.0, 1.0e-12, "zhpsvx_ solves reused x[1].real");
        ASSERT_EQ_DBL(__imag__ x[1], -6.0, 1.0e-12, "zhpsvx_ solves reused x[1].imag");
    }

    TEST_CASE("Reports a singular factorization failure without clobbering X");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {0};
        double _Complex ap[1] = {make_complex_double(0.0, 0.0)};
        double _Complex afp[1] = {make_complex_double(0.0, 0.0)};
        double _Complex b[1] = {make_complex_double(7.0, -2.0)};
        double _Complex x[1] = {make_complex_double(123.0, 5.0)};
        double rcond = 3.0;
        double ferr[1] = {4.0};
        double berr[1] = {5.0};
        double _Complex work[2] = {0};
        double rwork[1] = {0.0};

        zhpsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 1, "zhpsvx_ reports the failing first pivot");
        ASSERT_EQ_DBL(__real__ x[0], 123.0, 0.0, "zhpsvx_ leaves X.real unchanged on factorization failure");
        ASSERT_EQ_DBL(__imag__ x[0], 5.0, 0.0, "zhpsvx_ leaves X.imag unchanged on factorization failure");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zhpsvx_ clears the reciprocal condition estimate on failure");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        double _Complex ap[3] = {
            make_complex_double(2.0, 0.0),
            make_complex_double(0.0, 0.0),
            make_complex_double(-1.0, 0.0),
        };
        double _Complex afp[3] = {0};
        double _Complex b[2] = {
            make_complex_double(2.0, 2.0),
            make_complex_double(2.0, -3.0),
        };
        double _Complex x[2] = {
            make_complex_double(123.0, -7.0),
            make_complex_double(5.0, 6.0),
        };
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[4] = {0};
        double rwork[2] = {0.0, 0.0};

        zhpsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -11, "zhpsvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_DBL(__real__ x[0], 123.0, 0.0, "zhpsvx_ leaves X[0].real unchanged on error");
        ASSERT_EQ_DBL(__imag__ x[0], -7.0, 0.0, "zhpsvx_ leaves X[0].imag unchanged on error");
        ASSERT_EQ_DBL(__real__ x[1], 5.0, 0.0, "zhpsvx_ leaves X[1].real unchanged on error");
        ASSERT_EQ_DBL(__imag__ x[1], 6.0, 0.0, "zhpsvx_ leaves X[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zhpsvx_basic();
    print_test_summary("zhpsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
