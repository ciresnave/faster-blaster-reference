
/* Deterministic tests for cppsvx_. */
#include "../test_common.h"

typedef struct {
    float r;
    float i;
} lapack_complex_float;

extern void cppsvx_(char *fact, char *uplo, int *n, int *nrhs, lapack_complex_float *ap, lapack_complex_float *afp,
                    char *equed, float *s, lapack_complex_float *b, int *ldb, lapack_complex_float *x, int *ldx,
                    float *rcond, float *ferr, float *berr, lapack_complex_float *work, float *rwork, int *info);

static lapack_complex_float make_complex_float(float real_part, float imag_part) {
    lapack_complex_float value;

    value.r = real_part;
    value.i = imag_part;
    return value;
}

static void test_cppsvx_basic(void) {
    TEST_SUITE("cppsvx_ basic");

    TEST_CASE("Solves a 2x2 upper-packed Hermitian positive definite system with a fresh factorization");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        lapack_complex_float ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, -1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        lapack_complex_float afp[3] = {0};
        float s[2] = {0.0F, 0.0F};
        lapack_complex_float b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(6.0F, -1.0F),
        };
        lapack_complex_float x[2] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        lapack_complex_float work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cppsvx_ returns success");
        ASSERT_EQ_FLT(x[0].r, 1.0F, 1.0e-5F, "cppsvx_ solves x[0].real");
        ASSERT_EQ_FLT(x[0].i, 1.0F, 1.0e-5F, "cppsvx_ solves x[0].imag");
        ASSERT_EQ_FLT(x[1].r, 2.0F, 1.0e-5F, "cppsvx_ solves x[1].real");
        ASSERT_EQ_FLT(x[1].i, -1.0F, 1.0e-5F, "cppsvx_ solves x[1].imag");
        ASSERT_EQ_FLT(b[0].r, 5.0F, 0.0F, "cppsvx_ leaves B[0].real unchanged");
        ASSERT_EQ_FLT(b[0].i, 1.0F, 0.0F, "cppsvx_ leaves B[0].imag unchanged");
        ASSERT_EQ_FLT(b[1].r, 6.0F, 0.0F, "cppsvx_ leaves B[1].real unchanged");
        ASSERT_EQ_FLT(b[1].i, -1.0F, 0.0F, "cppsvx_ leaves B[1].imag unchanged");
        ASSERT_EQ_INT(equed, 'N', "cppsvx_ reports no equilibration for the basic case");
        ASSERT_TRUE(rcond > 0.0F, "cppsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "cppsvx_ keeps the reciprocal condition estimate bounded");
        ASSERT_TRUE(ferr[0] >= 0.0F, "cppsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "cppsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reports a factorization failure for a non-HPD packed matrix");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        lapack_complex_float ap[3] = {
            make_complex_float(1.0F, 0.0F),
            make_complex_float(2.0F, 0.0F),
            make_complex_float(1.0F, 0.0F),
        };
        lapack_complex_float afp[3] = {0};
        float s[2] = {0.0F, 0.0F};
        lapack_complex_float b[2] = {
            make_complex_float(7.0F, -2.0F),
            make_complex_float(3.0F, 1.0F),
        };
        lapack_complex_float x[2] = {
            make_complex_float(11.0F, 4.0F),
            make_complex_float(-5.0F, 2.0F),
        };
        float rcond = 3.0F;
        float ferr[1] = {1.0F};
        float berr[1] = {2.0F};
        lapack_complex_float work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 2, "cppsvx_ reports the failing second pivot");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "cppsvx_ reports zero reciprocal condition estimate on factorization failure");
        ASSERT_EQ_FLT(b[0].r, 7.0F, 0.0F, "cppsvx_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_FLT(b[0].i, -2.0F, 0.0F, "cppsvx_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_FLT(b[1].r, 3.0F, 0.0F, "cppsvx_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_FLT(b[1].i, 1.0F, 0.0F, "cppsvx_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        lapack_complex_float ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, -1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        lapack_complex_float afp[3] = {0};
        float s[2] = {0.0F, 0.0F};
        lapack_complex_float b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(6.0F, -1.0F),
        };
        lapack_complex_float x[2] = {
            make_complex_float(123.0F, -7.0F),
            make_complex_float(5.0F, 6.0F),
        };
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        lapack_complex_float work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -10, "cppsvx_ reports an invalid RHS leading dimension");
        ASSERT_EQ_FLT(x[0].r, 123.0F, 0.0F, "cppsvx_ leaves X[0].real unchanged on validation failure");
        ASSERT_EQ_FLT(x[0].i, -7.0F, 0.0F, "cppsvx_ leaves X[0].imag unchanged on validation failure");
        ASSERT_EQ_FLT(x[1].r, 5.0F, 0.0F, "cppsvx_ leaves X[1].real unchanged on validation failure");
        ASSERT_EQ_FLT(x[1].i, 6.0F, 0.0F, "cppsvx_ leaves X[1].imag unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_cppsvx_basic();
    print_test_summary("cppsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
