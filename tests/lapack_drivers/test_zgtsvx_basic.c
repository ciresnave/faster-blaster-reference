/* Deterministic tests for zgtsvx_. */
#include "../test_common.h"

typedef struct {
    double r;
    double i;
} lapack_complex_double;

extern void zgtsvx_(char *fact, char *trans, int *n, int *nrhs, lapack_complex_double *dl, lapack_complex_double *d,
                    lapack_complex_double *du, lapack_complex_double *dlf, lapack_complex_double *df,
                    lapack_complex_double *duf, lapack_complex_double *du2, int *ipiv, lapack_complex_double *b,
                    int *ldb, lapack_complex_double *x, int *ldx, double *rcond, double *ferr, double *berr,
                    lapack_complex_double *work, double *rwork, int *info);

static void test_zgtsvx_basic(void) {
    TEST_SUITE("zgtsvx_ basic");

    TEST_CASE("Solves a 1x1 complex tridiagonal system with error estimates");
    {
        char fact = 'N';
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        lapack_complex_double dl[1] = {{0.0, 0.0}};
        lapack_complex_double d[1] = {{4.0, 0.0}};
        lapack_complex_double du[1] = {{0.0, 0.0}};
        lapack_complex_double dlf[1] = {{0.0, 0.0}};
        lapack_complex_double df[1] = {{0.0, 0.0}};
        lapack_complex_double duf[1] = {{0.0, 0.0}};
        lapack_complex_double du2[1] = {{0.0, 0.0}};
        int ipiv[1] = {0};
        lapack_complex_double b[1] = {{8.0, 0.0}};
        lapack_complex_double x[1] = {{0.0, 0.0}};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        lapack_complex_double work[2] = {{0.0, 0.0}, {0.0, 0.0}};
        double rwork[1] = {0.0};

        zgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zgtsvx_ returns success");
        ASSERT_EQ_DBL(x[0].r, 2.0, 1.0e-12, "zgtsvx_ computes the real solution component");
        ASSERT_EQ_DBL(x[0].i, 0.0, 1.0e-12, "zgtsvx_ computes the imaginary solution component");
        ASSERT_TRUE(rcond > 0.0, "zgtsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0, "zgtsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "zgtsvx_ reports a nonnegative backward error estimate");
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
        lapack_complex_double dl[1] = {{0.0, 0.0}};
        lapack_complex_double d[1] = {{4.0, 0.0}};
        lapack_complex_double du[1] = {{0.0, 0.0}};
        lapack_complex_double dlf[1] = {{0.0, 0.0}};
        lapack_complex_double df[1] = {{0.0, 0.0}};
        lapack_complex_double duf[1] = {{0.0, 0.0}};
        lapack_complex_double du2[1] = {{0.0, 0.0}};
        int ipiv[1] = {0};
        lapack_complex_double b[1] = {{8.0, 0.0}};
        lapack_complex_double x[1] = {{123.0, -7.0}};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        lapack_complex_double work[2] = {{0.0, 0.0}, {0.0, 0.0}};
        double rwork[1] = {0.0};

        zgtsvx_(&fact, &trans, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, rwork, &info);

        ASSERT_EQ_INT(info, -14, "zgtsvx_ reports an invalid leading dimension");
        ASSERT_EQ_DBL(x[0].r, 123.0, 0.0, "zgtsvx_ leaves X.real unchanged on error");
        ASSERT_EQ_DBL(x[0].i, -7.0, 0.0, "zgtsvx_ leaves X.imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zgtsvx_basic();
    print_test_summary("zgtsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
