
/* Deterministic tests for zptsvx_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value;

    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_zptsvx_basic(void) {
    TEST_SUITE("zptsvx_ basic");

    TEST_CASE("Solves a 2x2 complex Hermitian positive definite tridiagonal system with a fresh factorization");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {make_complex_double(1.0, 1.0)};
        double df[2] = {0.0, 0.0};
        double _Complex ef[1] = {make_complex_double(0.0, 0.0)};
        double _Complex b[2] = {
            make_complex_double(5.0, 1.0),
            make_complex_double(10.0, -3.0),
        };
        double _Complex x[2] = {0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[4] = {0};
        double rwork[2] = {0.0, 0.0};

        zptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zptsvx_ returns success");
        ASSERT_EQ_DBL(__real__(x[0]), 1.0, 1.0e-12, "zptsvx_ solves x[0].real");
        ASSERT_EQ_DBL(__imag__(x[0]), 1.0, 1.0e-12, "zptsvx_ solves x[0].imag");
        ASSERT_EQ_DBL(__real__(x[1]), 2.0, 1.0e-12, "zptsvx_ solves x[1].real");
        ASSERT_EQ_DBL(__imag__(x[1]), -1.0, 1.0e-12, "zptsvx_ solves x[1].imag");
        ASSERT_TRUE(rcond > 0.0, "zptsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "zptsvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0, "zptsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "zptsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reports a singular 1x1 factorization failure");
    {
        char fact = 'N';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        double d[1] = {0.0};
        double _Complex e[1] = {make_complex_double(0.0, 0.0)};
        double df[1] = {0.0};
        double _Complex ef[1] = {make_complex_double(0.0, 0.0)};
        double _Complex b[1] = {make_complex_double(5.0, -2.0)};
        double _Complex x[1] = {make_complex_double(7.0, 4.0)};
        double rcond = 3.0;
        double ferr[1] = {1.0};
        double berr[1] = {2.0};
        double _Complex work[2] = {0};
        double rwork[1] = {0.0};

        zptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 1, "zptsvx_ reports the failing first pivot");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zptsvx_ reports zero reciprocal condition estimate on factorization failure");
        ASSERT_EQ_DBL(__real__(x[0]), 7.0, 0.0, "zptsvx_ leaves X.real unchanged on factorization failure");
        ASSERT_EQ_DBL(__imag__(x[0]), 4.0, 0.0, "zptsvx_ leaves X.imag unchanged on factorization failure");
        ASSERT_EQ_DBL(ferr[0], 1.0, 0.0, "zptsvx_ leaves FERR unchanged on factorization failure");
        ASSERT_EQ_DBL(berr[0], 2.0, 0.0, "zptsvx_ leaves BERR unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short solution leading dimension");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 1;
        int info = 0;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {make_complex_double(1.0, 1.0)};
        double df[2] = {0.0, 0.0};
        double _Complex ef[1] = {make_complex_double(0.0, 0.0)};
        double _Complex b[2] = {
            make_complex_double(5.0, 1.0),
            make_complex_double(10.0, -3.0),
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

        zptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, -11, "zptsvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_DBL(__real__(x[0]), 123.0, 0.0, "zptsvx_ leaves X[0].real unchanged on error");
        ASSERT_EQ_DBL(__imag__(x[0]), -7.0, 0.0, "zptsvx_ leaves X[0].imag unchanged on error");
        ASSERT_EQ_DBL(__real__(x[1]), 5.0, 0.0, "zptsvx_ leaves X[1].real unchanged on error");
        ASSERT_EQ_DBL(__imag__(x[1]), 6.0, 0.0, "zptsvx_ leaves X[1].imag unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_zptsvx_basic();
    print_test_summary("zptsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
