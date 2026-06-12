/* Deterministic tests for cgtsvx_. */
#include "../test_common.h"

typedef struct {
    float r;
    float i;
} lapack_complex_float;

extern void cgtsvx_(char *fact, char *trans, int *n, int *nrhs, lapack_complex_float *dl, lapack_complex_float *d,
                    lapack_complex_float *du, lapack_complex_float *dlf, lapack_complex_float *df,
                    lapack_complex_float *duf, lapack_complex_float *du2, int *ipiv, lapack_complex_float *b, int *ldb,
                    lapack_complex_float *x, int *ldx, float *rcond, float *ferr, float *berr,
                    lapack_complex_float *work, float *rwork, int *info);

static void test_cgtsvx_basic(void) {
    TEST_SUITE("cgtsvx_ basic");

    TEST_CASE("Solves a 1x1 complex tridiagonal system with error estimates");
    {
        char fact = 'N';
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        lapack_complex_float dl[1] = {{0.0F, 0.0F}};
        lapack_complex_float d[1] = {{4.0F, 0.0F}};
        lapack_complex_float du[1] = {{0.0F, 0.0F}};
        lapack_complex_float dlf[1] = {{0.0F, 0.0F}};
        lapack_complex_float df[1] = {{0.0F, 0.0F}};
        lapack_complex_float duf[1] = {{0.0F, 0.0F}};
        lapack_complex_float du2[1] = {{0.0F, 0.0F}};
        int ipiv[1] = {0};
        lapack_complex_float b[1] = {{8.0F, 0.0F}};
        lapack_complex_float x[1] = {{0.0F, 0.0F}};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        lapack_complex_float work[2] = {{0.0F, 0.0F}, {0.0F, 0.0F}};
        float rwork[1] = {0.0F};

        cgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cgtsvx_ returns success");
        ASSERT_EQ_FLT(x[0].r, 2.0F, 1.0e-5F, "cgtsvx_ computes the real solution component");
        ASSERT_EQ_FLT(x[0].i, 0.0F, 1.0e-5F, "cgtsvx_ computes the imaginary solution component");
        ASSERT_TRUE(rcond > 0.0F, "cgtsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0F, "cgtsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "cgtsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 0;
        int ldx = 1;
        int info = 0;
        lapack_complex_float dl[1] = {{0.0F, 0.0F}};
        lapack_complex_float d[1] = {{4.0F, 0.0F}};
        lapack_complex_float du[1] = {{0.0F, 0.0F}};
        lapack_complex_float dlf[1] = {{0.0F, 0.0F}};
        lapack_complex_float df[1] = {{0.0F, 0.0F}};
        lapack_complex_float duf[1] = {{0.0F, 0.0F}};
        lapack_complex_float du2[1] = {{0.0F, 0.0F}};
        int ipiv[1] = {0};
        lapack_complex_float b[1] = {{8.0F, 0.0F}};
        lapack_complex_float x[1] = {{123.0F, -7.0F}};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        lapack_complex_float work[2] = {{0.0F, 0.0F}, {0.0F, 0.0F}};
        float rwork[1] = {0.0F};

        cgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(info, -14, "cgtsvx_ reports an invalid leading dimension");
        ASSERT_EQ_FLT(x[0].r, 123.0F, 0.0F, "cgtsvx_ leaves X.real unchanged on error");
        ASSERT_EQ_FLT(x[0].i, -7.0F, 0.0F, "cgtsvx_ leaves X.imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_cgtsvx_basic();
    print_test_summary("cgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
