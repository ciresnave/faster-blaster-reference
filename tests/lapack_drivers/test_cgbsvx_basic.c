
/* Deterministic tests for cgbsvx_. */
#include "../test_common.h"

typedef struct {
    float r;
    float i;
} lapack_complex_float;

extern void cgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, lapack_complex_float *ab, int *ldab,
                    lapack_complex_float *afb, int *ldafb, int *ipiv, char *equed, float *r_vec, float *c_vec,
                    lapack_complex_float *b, int *ldb, lapack_complex_float *x, int *ldx, float *rcond, float *ferr,
                    float *berr, lapack_complex_float *work, float *rwork, int *info);

static lapack_complex_float make_complex_float(float real_part, float imag_part) {
    lapack_complex_float value;

    value.r = real_part;
    value.i = imag_part;
    return value;
}

static void fill_reference_band(lapack_complex_float *ab) {
    memset(ab, 0, 9 * sizeof(*ab));
    ab[1] = make_complex_float(4.0F, 0.0F);
    ab[2] = make_complex_float(2.0F, 0.0F);
    ab[3] = make_complex_float(1.0F, 0.0F);
    ab[4] = make_complex_float(5.0F, 0.0F);
    ab[5] = make_complex_float(3.0F, 0.0F);
    ab[6] = make_complex_float(1.0F, 0.0F);
    ab[7] = make_complex_float(6.0F, 0.0F);
}

static void test_cgbsvx_basic(void) {
    TEST_SUITE("cgbsvx_ basic");

    TEST_CASE("Solves a 3x3 complex banded system with a fresh factorization");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 3;
        int ldafb = 4;
        int ldb = 3;
        int ldx = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        lapack_complex_float ab[9];
        lapack_complex_float afb[12] = {0};
        float r_vec[3] = {0.0F, 0.0F, 0.0F};
        float c_vec[3] = {0.0F, 0.0F, 0.0F};
        lapack_complex_float b[3] = {
            make_complex_float(6.0F, 3.0F),
            make_complex_float(11.0F, -1.0F),
            make_complex_float(0.0F, 9.0F),
        };
        lapack_complex_float x[3] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        lapack_complex_float work[6] = {0};
        float rwork[3] = {0.0F, 0.0F, 0.0F};

        fill_reference_band(ab);
        cgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cgbsvx_ returns success");
        ASSERT_TRUE(equed == 'N', "cgbsvx_ leaves EQUED as N when no equilibration is requested");
        ASSERT_EQ_FLT(x[0].r, 1.0F, 1.0e-4F, "cgbsvx_ solves x[0].real");
        ASSERT_EQ_FLT(x[0].i, 1.0F, 1.0e-4F, "cgbsvx_ solves x[0].imag");
        ASSERT_EQ_FLT(x[1].r, 2.0F, 1.0e-4F, "cgbsvx_ solves x[1].real");
        ASSERT_EQ_FLT(x[1].i, -1.0F, 1.0e-4F, "cgbsvx_ solves x[1].imag");
        ASSERT_EQ_FLT(x[2].r, -1.0F, 1.0e-4F, "cgbsvx_ solves x[2].real");
        ASSERT_EQ_FLT(x[2].i, 2.0F, 1.0e-4F, "cgbsvx_ solves x[2].imag");
        ASSERT_TRUE(rcond > 0.0F, "cgbsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "cgbsvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0F, "cgbsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "cgbsvx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(rwork[0] > 0.0F, "cgbsvx_ stores a positive reciprocal pivot-growth estimate");
    }

    TEST_CASE("Reuses a caller-supplied factorization");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = 'N';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 3;
        int ldafb = 4;
        int ldb = 3;
        int ldx = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        lapack_complex_float ab[9];
        lapack_complex_float afb[12] = {0};
        float r_vec[3] = {0.0F, 0.0F, 0.0F};
        float c_vec[3] = {0.0F, 0.0F, 0.0F};
        lapack_complex_float b1[3] = {
            make_complex_float(6.0F, 3.0F),
            make_complex_float(11.0F, -1.0F),
            make_complex_float(0.0F, 9.0F),
        };
        lapack_complex_float x1[3] = {0};
        lapack_complex_float b2[3] = {
            make_complex_float(8.0F, -3.0F),
            make_complex_float(5.0F, 3.0F),
            make_complex_float(6.0F, 3.0F),
        };
        lapack_complex_float x2[3] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        lapack_complex_float work[6] = {0};
        float rwork[3] = {0.0F, 0.0F, 0.0F};

        fill_reference_band(ab);
        cgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b1, &ldb, x1,
                &ldx, &rcond, ferr, berr, work, rwork, &info);

        fact = 'F';
        rcond = 0.0F;
        ferr[0] = 0.0F;
        berr[0] = 0.0F;
        cgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b2, &ldb, x2,
                &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cgbsvx_ accepts a precomputed factorization");
        ASSERT_EQ_FLT(x2[0].r, 2.0F, 1.0e-4F, "cgbsvx_ reuses the factorization for x[0].real");
        ASSERT_EQ_FLT(x2[0].i, -1.0F, 1.0e-4F, "cgbsvx_ reuses the factorization for x[0].imag");
        ASSERT_EQ_FLT(x2[1].r, 0.0F, 1.0e-4F, "cgbsvx_ reuses the factorization for x[1].real");
        ASSERT_EQ_FLT(x2[1].i, 1.0F, 1.0e-4F, "cgbsvx_ reuses the factorization for x[1].imag");
        ASSERT_EQ_FLT(x2[2].r, 1.0F, 1.0e-4F, "cgbsvx_ reuses the factorization for x[2].real");
        ASSERT_EQ_FLT(x2[2].i, 0.0F, 1.0e-4F, "cgbsvx_ reuses the factorization for x[2].imag");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 3;
        int ldafb = 4;
        int ldb = 2;
        int ldx = 3;
        int info = 0;
        int ipiv[3] = {0, 0, 0};
        lapack_complex_float ab[9];
        lapack_complex_float afb[12] = {0};
        float r_vec[3] = {0.0F, 0.0F, 0.0F};
        float c_vec[3] = {0.0F, 0.0F, 0.0F};
        lapack_complex_float b[3] = {
            make_complex_float(6.0F, 3.0F),
            make_complex_float(11.0F, -1.0F),
            make_complex_float(0.0F, 9.0F),
        };
        lapack_complex_float x[3] = {
            make_complex_float(123.0F, -7.0F),
            make_complex_float(5.0F, 6.0F),
            make_complex_float(-1.0F, 2.0F),
        };
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        lapack_complex_float work[6] = {0};
        float rwork[3] = {0.0F, 0.0F, 0.0F};

        fill_reference_band(ab);
        cgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -16, "cgbsvx_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(x[0].r, 123.0F, 0.0F, "cgbsvx_ leaves X[0].real unchanged on error");
        ASSERT_EQ_FLT(x[0].i, -7.0F, 0.0F, "cgbsvx_ leaves X[0].imag unchanged on error");
        ASSERT_EQ_FLT(x[1].r, 5.0F, 0.0F, "cgbsvx_ leaves X[1].real unchanged on error");
        ASSERT_EQ_FLT(x[1].i, 6.0F, 0.0F, "cgbsvx_ leaves X[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_cgbsvx_basic();
    print_test_summary("cgbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
