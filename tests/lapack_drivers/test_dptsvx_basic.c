/* Deterministic tests for dptsvx_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dptsvx_basic(void) {
    TEST_SUITE("dptsvx_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite tridiagonal system with a fresh factorization");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        double d[2] = {4.0, 5.0};
        double e[1] = {1.0};
        double df[2] = {0.0, 0.0};
        double ef[1] = {0.0};
        double b[2] = {6.0, 11.0};
        double x[2] = {0.0, 0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &info);

        ASSERT_EQ_INT(info, 0, "dptsvx_ returns success");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dptsvx_ solves x[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dptsvx_ solves x[1]");
        ASSERT_EQ_DBL(b[0], 6.0, 0.0, "dptsvx_ leaves B[0] unchanged");
        ASSERT_EQ_DBL(b[1], 11.0, 0.0, "dptsvx_ leaves B[1] unchanged");
        ASSERT_TRUE(rcond > 0.0, "dptsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "dptsvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0, "dptsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "dptsvx_ reports a nonnegative backward error estimate");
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
        double e[1] = {0.0};
        double df[1] = {0.0};
        double ef[1] = {0.0};
        double b[1] = {5.0};
        double x[1] = {7.0};
        double rcond = 3.0;
        double ferr[1] = {1.0};
        double berr[1] = {2.0};
        double work[1] = {0.0};

        dptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &info);

        ASSERT_EQ_INT(info, 1, "dptsvx_ reports the failing first pivot");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dptsvx_ reports zero reciprocal condition estimate on factorization failure");
        ASSERT_EQ_DBL(x[0], 7.0, 0.0, "dptsvx_ leaves X unchanged on factorization failure");
        ASSERT_EQ_DBL(ferr[0], 1.0, 0.0, "dptsvx_ leaves FERR unchanged on factorization failure");
        ASSERT_EQ_DBL(berr[0], 2.0, 0.0, "dptsvx_ leaves BERR unchanged on factorization failure");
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
        double e[1] = {1.0};
        double df[2] = {0.0, 0.0};
        double ef[1] = {0.0};
        double b[2] = {6.0, 11.0};
        double x[2] = {123.0, -7.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[2] = {0.0, 0.0};

        dptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &info);

        ASSERT_EQ_INT(info, -11, "dptsvx_ reports an invalid leading dimension for X");
        ASSERT_EQ_DBL(x[0], 123.0, 0.0, "dptsvx_ leaves X[0] unchanged on error");
        ASSERT_EQ_DBL(x[1], -7.0, 0.0, "dptsvx_ leaves X[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_dptsvx_basic();
    print_test_summary("dptsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
