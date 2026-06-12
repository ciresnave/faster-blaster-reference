/* Deterministic tests for chesvx_. */
#include "../test_common.h"

extern void chesvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
                    int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
                    float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_chesvx_basic(void) {
    TEST_SUITE("chesvx_ basic");

    TEST_CASE("Solves a 2x2 diagonal Hermitian indefinite system with expert outputs");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int lwork = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {
            make_complex_float(2.0F, 0.0F),
            make_complex_float(0.0F, 0.0F),
            make_complex_float(0.0F, 0.0F),
            make_complex_float(-1.0F, 0.0F),
        };
        float _Complex af[4] = {0};
        float _Complex b[2] = {
            make_complex_float(2.0F, 2.0F),
            make_complex_float(2.0F, -3.0F),
        };
        float _Complex x[2] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[2] = {0};
        float rwork[2] = {0.0F, 0.0F};

        chesvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);

        ASSERT_EQ_INT(info, 0, "chesvx_ returns success");
        ASSERT_EQ_FLT(__real__ x[0], 1.0F, 1.0e-5F, "chesvx_ solves x[0].real");
        ASSERT_EQ_FLT(__imag__ x[0], 1.0F, 1.0e-5F, "chesvx_ solves x[0].imag");
        ASSERT_EQ_FLT(__real__ x[1], -2.0F, 1.0e-5F, "chesvx_ solves x[1].real");
        ASSERT_EQ_FLT(__imag__ x[1], 3.0F, 1.0e-5F, "chesvx_ solves x[1].imag");
        ASSERT_EQ_FLT(__real__ b[0], 2.0F, 0.0F, "chesvx_ leaves B[0].real unchanged");
        ASSERT_EQ_FLT(__imag__ b[0], 2.0F, 0.0F, "chesvx_ leaves B[0].imag unchanged");
        ASSERT_TRUE(rcond > 0.0F, "chesvx_ reports a positive reciprocal condition estimate");
        ASSERT_EQ_FLT(ferr[0], 0.0F, 0.0F, "chesvx_ reports zero forward error in the reduced path");
        ASSERT_EQ_FLT(berr[0], 0.0F, 0.0F, "chesvx_ reports zero backward error in the reduced path");
    }

    TEST_CASE("Reports a singular factorization failure without clobbering X");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int lda = 1;
        int ldaf = 1;
        int ldb = 1;
        int ldx = 1;
        int lwork = 1;
        int info = -1;
        int ipiv[1] = {0};
        float _Complex a[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex af[1] = {make_complex_float(0.0F, 0.0F)};
        float _Complex b[1] = {make_complex_float(7.0F, -2.0F)};
        float _Complex x[1] = {make_complex_float(123.0F, 5.0F)};
        float rcond = 3.0F;
        float ferr[1] = {4.0F};
        float berr[1] = {5.0F};
        float _Complex work[1] = {0};
        float rwork[1] = {0.0F};

        chesvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);

        ASSERT_EQ_INT(info, 1, "chesvx_ reports the failing first pivot");
        ASSERT_EQ_FLT(__real__ x[0], 123.0F, 0.0F, "chesvx_ leaves X.real unchanged on factorization failure");
        ASSERT_EQ_FLT(__imag__ x[0], 5.0F, 0.0F, "chesvx_ leaves X.imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 1;
        int lwork = 2;
        int info = 0;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {
            make_complex_float(2.0F, 0.0F),
            make_complex_float(0.0F, 0.0F),
            make_complex_float(0.0F, 0.0F),
            make_complex_float(-1.0F, 0.0F),
        };
        float _Complex af[4] = {0};
        float _Complex b[2] = {
            make_complex_float(2.0F, 2.0F),
            make_complex_float(2.0F, -3.0F),
        };
        float _Complex x[2] = {
            make_complex_float(123.0F, -7.0F),
            make_complex_float(5.0F, 6.0F),
        };
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[2] = {0};
        float rwork[2] = {0.0F, 0.0F};

        chesvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &lwork,
                rwork, &info);

        ASSERT_EQ_INT(info, -13, "chesvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_FLT(__real__ x[0], 123.0F, 0.0F, "chesvx_ leaves X[0].real unchanged on error");
        ASSERT_EQ_FLT(__imag__ x[0], -7.0F, 0.0F, "chesvx_ leaves X[0].imag unchanged on error");
        ASSERT_EQ_FLT(__real__ x[1], 5.0F, 0.0F, "chesvx_ leaves X[1].real unchanged on error");
        ASSERT_EQ_FLT(__imag__ x[1], 6.0F, 0.0F, "chesvx_ leaves X[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_chesvx_basic();
    print_test_summary("chesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
