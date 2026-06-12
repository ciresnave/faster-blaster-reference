/* Deterministic tests for cspsvx_. */
#include "../test_common.h"

extern void cspsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
                    float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern void csptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_cspsvx_basic(void) {
    TEST_SUITE("cspsvx_ basic");

    TEST_CASE("Solves a 2x2 packed complex symmetric system with expert outputs");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, 1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex afp[3] = {0};
        float _Complex b[2] = {
            make_complex_float(7.0F, 1.0F),
            make_complex_float(7.0F, -2.0F),
        };
        float _Complex x[2] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cspsvx_ returns success");
        ASSERT_EQ_FLT(__real__ x[0], 1.0F, 1.0e-5F, "cspsvx_ solves x[0].real");
        ASSERT_EQ_FLT(__imag__ x[0], 0.0F, 1.0e-5F, "cspsvx_ solves x[0].imag");
        ASSERT_EQ_FLT(__real__ x[1], 2.0F, 1.0e-5F, "cspsvx_ solves x[1].real");
        ASSERT_EQ_FLT(__imag__ x[1], -1.0F, 1.0e-5F, "cspsvx_ solves x[1].imag");
        ASSERT_EQ_FLT(__real__ b[0], 7.0F, 0.0F, "cspsvx_ leaves B[0].real unchanged");
        ASSERT_EQ_FLT(__imag__ b[0], 1.0F, 0.0F, "cspsvx_ leaves B[0].imag unchanged");
        ASSERT_TRUE(rcond > 0.0F, "cspsvx_ reports a positive reciprocal condition estimate");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 0.0F, "cspsvx_ reports zero forward error in the reduced path");
        ASSERT_EQ_FLT(berr[0], 0.0F, 0.0F, "cspsvx_ reports zero backward error in the reduced path");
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
        float _Complex ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, 1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex afp[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, 1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(5.0F, -3.0F),
            make_complex_float(0.0F, 7.0F),
        };
        float _Complex x[2] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        csptrf_(&uplo, &n, afp, ipiv, &factor_info);
        ASSERT_EQ_INT(factor_info, 0, "csptrf_ produces the reusable packed factorization");

        cspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cspsvx_ accepts a caller-supplied factorization");
        ASSERT_EQ_FLT(__real__ x[0], 2.0F, 1.0e-5F, "cspsvx_ solves reused x[0].real");
        ASSERT_EQ_FLT(__imag__ x[0], -1.0F, 1.0e-5F, "cspsvx_ solves reused x[0].imag");
        ASSERT_EQ_FLT(__real__ x[1], -1.0F, 1.0e-5F, "cspsvx_ solves reused x[1].real");
        ASSERT_EQ_FLT(__imag__ x[1], 2.0F, 1.0e-5F, "cspsvx_ solves reused x[1].imag");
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
        float _Complex ap[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex afp[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex b[1] = {make_complex_float(7.0F, -2.0F)};
        float _Complex x[1] = {make_complex_float(123.0F, 5.0F)};
        float rcond = 3.0F;
        float ferr[1] = {4.0F};
        float berr[1] = {5.0F};
        float _Complex work[2] = {0};
        float rwork[1] = {0.0F};

        cspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 1, "cspsvx_ reports the failing first pivot");
        ASSERT_EQ_FLT(__real__ x[0], 123.0F, 0.0F, "cspsvx_ leaves X.real unchanged on factorization failure");
        ASSERT_EQ_FLT(__imag__ x[0], 5.0F, 0.0F, "cspsvx_ leaves X.imag unchanged on factorization failure");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "cspsvx_ clears the reciprocal condition estimate on failure");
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
        float _Complex ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, 1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex afp[3] = {0};
        float _Complex b[2] = {
            make_complex_float(7.0F, 1.0F),
            make_complex_float(7.0F, -2.0F),
        };
        float _Complex x[2] = {
            make_complex_float(123.0F, -7.0F),
            make_complex_float(5.0F, 6.0F),
        };
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -11, "cspsvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_FLT(__real__ x[0], 123.0F, 0.0F, "cspsvx_ leaves X[0].real unchanged on error");
        ASSERT_EQ_FLT(__imag__ x[0], -7.0F, 0.0F, "cspsvx_ leaves X[0].imag unchanged on error");
        ASSERT_EQ_FLT(__real__ x[1], 5.0F, 0.0F, "cspsvx_ leaves X[1].real unchanged on error");
        ASSERT_EQ_FLT(__imag__ x[1], 6.0F, 0.0F, "cspsvx_ leaves X[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_cspsvx_basic();
    print_test_summary("cspsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
