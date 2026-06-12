
/* Deterministic tests for cposvx_. */
#include "../test_common.h"

extern void cposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda,
                    float _Complex *af, int *ldaf, char *equed, float *s, float _Complex *b, int *ldb,
                    float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work,
                    float *rwork, int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void fill_hpd_lower(float _Complex *a) {
    a[0] = make_complex_float(4.0F, 0.0F);
    a[1] = make_complex_float(1.0F, 1.0F);
    a[2] = make_complex_float(0.0F, 0.0F);
    a[3] = make_complex_float(5.0F, 0.0F);
}

static void test_cposvx_basic(void) {
    TEST_SUITE("cposvx_ basic");

    TEST_CASE("Solves a 2x2 Hermitian positive definite system with a fresh factorization");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float _Complex a[4];
        float _Complex af[4] = {0};
        float s[2] = {0.0F, 0.0F};
        float _Complex b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(10.0F, -3.0F),
        };
        float _Complex x[2] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        fill_hpd_lower(a);
        cposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work,
                rwork, &info);

        ASSERT_EQ_INT(info, 0, "cposvx_ returns success");
        ASSERT_TRUE(equed == 'N', "cposvx_ leaves EQUED as N when no equilibration is requested");
        ASSERT_EQ_FLT(s[0], 1.0F, 0.0F, "cposvx_ initializes S[0] to 1 without equilibration");
        ASSERT_EQ_FLT(s[1], 1.0F, 0.0F, "cposvx_ initializes S[1] to 1 without equilibration");
        ASSERT_EQ_FLT(__real__ x[0], 1.0F, 1.0e-5F, "cposvx_ solves x[0].real");
        ASSERT_EQ_FLT(__imag__ x[0], 1.0F, 1.0e-5F, "cposvx_ solves x[0].imag");
        ASSERT_EQ_FLT(__real__ x[1], 2.0F, 1.0e-5F, "cposvx_ solves x[1].real");
        ASSERT_EQ_FLT(__imag__ x[1], -1.0F, 1.0e-5F, "cposvx_ solves x[1].imag");
        ASSERT_TRUE(rcond > 0.0F, "cposvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "cposvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0F, "cposvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "cposvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reuses a caller-supplied factorization");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float _Complex a[4];
        float _Complex af[4] = {0};
        float s[2] = {1.0F, 1.0F};
        float _Complex b1[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(10.0F, -3.0F),
        };
        float _Complex x1[2] = {0};
        float _Complex b2[2] = {
            make_complex_float(8.75F, -4.25F),
            make_complex_float(5.5F, 2.25F),
        };
        float _Complex x2[2] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        fill_hpd_lower(a);
        cposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b1, &ldb, x1, &ldx, &rcond, ferr, berr, work,
                rwork, &info);

        fact = 'F';
        rcond = 0.0F;
        ferr[0] = 0.0F;
        berr[0] = 0.0F;
        cposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b2, &ldb, x2, &ldx, &rcond, ferr, berr, work,
                rwork, &info);

        ASSERT_EQ_INT(info, 0, "cposvx_ accepts a precomputed factorization");
        ASSERT_EQ_FLT(__real__ x2[0], 2.0F, 1.0e-5F, "cposvx_ reuses the factorization for x[0].real");
        ASSERT_EQ_FLT(__imag__ x2[0], -1.0F, 1.0e-5F, "cposvx_ reuses the factorization for x[0].imag");
        ASSERT_EQ_FLT(__real__ x2[1], 0.5F, 1.0e-5F, "cposvx_ reuses the factorization for x[1].real");
        ASSERT_EQ_FLT(__imag__ x2[1], 0.25F, 1.0e-5F, "cposvx_ reuses the factorization for x[1].imag");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldaf = 2;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        float _Complex a[4];
        float _Complex af[4] = {0};
        float s[2] = {0.0F, 0.0F};
        float _Complex b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(10.0F, -3.0F),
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

        fill_hpd_lower(a);
        cposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work,
                rwork, &info);

        ASSERT_EQ_INT(info, -12, "cposvx_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(__real__ x[0], 123.0F, 0.0F, "cposvx_ leaves X[0].real unchanged on error");
        ASSERT_EQ_FLT(__imag__ x[0], -7.0F, 0.0F, "cposvx_ leaves X[0].imag unchanged on error");
        ASSERT_EQ_FLT(__real__ x[1], 5.0F, 0.0F, "cposvx_ leaves X[1].real unchanged on error");
        ASSERT_EQ_FLT(__imag__ x[1], 6.0F, 0.0F, "cposvx_ leaves X[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_cposvx_basic();
    print_test_summary("cposvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
