
/* Deterministic tests for cpbsvx_. */
#include "../test_common.h"

typedef struct {
    float r;
    float i;
} lapack_complex_float;

extern void cpbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, lapack_complex_float *ab, int *ldab,
                    lapack_complex_float *afb, int *ldafb, char *equed, float *s, lapack_complex_float *b, int *ldb,
                    lapack_complex_float *x, int *ldx, float *rcond, float *ferr, float *berr,
                    lapack_complex_float *work, float *rwork, int *info);

static lapack_complex_float make_complex_float(float real_part, float imag_part) {
    lapack_complex_float value;

    value.r = real_part;
    value.i = imag_part;
    return value;
}

static void test_cpbsvx_basic(void) {
    TEST_SUITE("cpbsvx_ basic");

    TEST_CASE("Solves a 2x2 upper-stored Hermitian positive definite banded system with a fresh factorization");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        lapack_complex_float ab[4] = {
            make_complex_float(0.0F, 0.0F),
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, -1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        lapack_complex_float afb[4] = {0};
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

        cpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cpbsvx_ returns success");
        ASSERT_EQ_FLT(x[0].r, 1.0F, 1.0e-5F, "cpbsvx_ solves x[0].real");
        ASSERT_EQ_FLT(x[0].i, 1.0F, 1.0e-5F, "cpbsvx_ solves x[0].imag");
        ASSERT_EQ_FLT(x[1].r, 2.0F, 1.0e-5F, "cpbsvx_ solves x[1].real");
        ASSERT_EQ_FLT(x[1].i, -1.0F, 1.0e-5F, "cpbsvx_ solves x[1].imag");
        ASSERT_EQ_FLT(b[0].r, 5.0F, 0.0F, "cpbsvx_ leaves B[0].real unchanged");
        ASSERT_EQ_FLT(b[0].i, 1.0F, 0.0F, "cpbsvx_ leaves B[0].imag unchanged");
        ASSERT_EQ_FLT(b[1].r, 6.0F, 0.0F, "cpbsvx_ leaves B[1].real unchanged");
        ASSERT_EQ_FLT(b[1].i, -1.0F, 0.0F, "cpbsvx_ leaves B[1].imag unchanged");
        ASSERT_EQ_INT(equed, 'N', "cpbsvx_ reports no equilibration for the basic case");
        ASSERT_TRUE(rcond > 0.0F, "cpbsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "cpbsvx_ keeps the reciprocal condition estimate bounded");
        ASSERT_TRUE(ferr[0] >= 0.0F, "cpbsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "cpbsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reports a factorization failure for a non-HPD banded matrix");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        lapack_complex_float ab[4] = {
            make_complex_float(0.0F, 0.0F),
            make_complex_float(1.0F, 0.0F),
            make_complex_float(2.0F, 0.0F),
            make_complex_float(1.0F, 0.0F),
        };
        lapack_complex_float afb[4] = {0};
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

        cpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(info, 2, "cpbsvx_ reports the failing second pivot");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "cpbsvx_ reports zero reciprocal condition estimate on factorization failure");
        ASSERT_EQ_FLT(b[0].r, 7.0F, 0.0F, "cpbsvx_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_FLT(b[0].i, -2.0F, 0.0F, "cpbsvx_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_FLT(b[1].r, 3.0F, 0.0F, "cpbsvx_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_FLT(b[1].i, 1.0F, 0.0F, "cpbsvx_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldafb = 2;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        lapack_complex_float ab[4] = {
            make_complex_float(0.0F, 0.0F),
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, -1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        lapack_complex_float afb[4] = {0};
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

        cpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(info, -13, "cpbsvx_ reports an invalid RHS leading dimension");
        ASSERT_EQ_FLT(x[0].r, 123.0F, 0.0F, "cpbsvx_ leaves X[0].real unchanged on validation failure");
        ASSERT_EQ_FLT(x[0].i, -7.0F, 0.0F, "cpbsvx_ leaves X[0].imag unchanged on validation failure");
        ASSERT_EQ_FLT(x[1].r, 5.0F, 0.0F, "cpbsvx_ leaves X[1].real unchanged on validation failure");
        ASSERT_EQ_FLT(x[1].i, 6.0F, 0.0F, "cpbsvx_ leaves X[1].imag unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_cpbsvx_basic();
    print_test_summary("cpbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
