/* Deterministic tests for dgbsvx_. */
#include "../test_common.h"

extern void dgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb,
                    int *ldafb, int *ipiv, char *equed, double *r_vec, double *c_vec, double *b, int *ldb, double *x,
                    int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);

static void fill_reference_band(double *ab) {
    memset(ab, 0, 12 * sizeof(double));
    ab[2] = 4.0;
    ab[3] = 2.0;
    ab[5] = 1.0;
    ab[6] = 5.0;
    ab[7] = 3.0;
    ab[9] = 1.0;
    ab[10] = 6.0;
}

static void test_dgbsvx_basic(void) {
    TEST_SUITE("dgbsvx_ basic");

    TEST_CASE("Solves a 3x3 real banded system with a fresh factorization");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 4;
        int ldafb = 4;
        int ldb = 3;
        int ldx = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        int iwork[3] = {0, 0, 0};
        double ab[12];
        double afb[12] = {0.0};
        double r_vec[3] = {0.0, 0.0, 0.0};
        double c_vec[3] = {0.0, 0.0, 0.0};
        double b[3] = {6.0, 15.0, 24.0};
        double x[3] = {0.0, 0.0, 0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[9] = {0.0};

        fill_reference_band(ab);
        dgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dgbsvx_ returns success");
        ASSERT_TRUE(equed == 'N', "dgbsvx_ leaves EQUED as N when no equilibration is requested");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dgbsvx_ solves x[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dgbsvx_ solves x[1]");
        ASSERT_EQ_DBL(x[2], 3.0, 1.0e-12, "dgbsvx_ solves x[2]");
        ASSERT_TRUE(rcond > 0.0, "dgbsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0, "dgbsvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0, "dgbsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0, "dgbsvx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(work[0] > 0.0, "dgbsvx_ stores a positive reciprocal pivot-growth estimate");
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
        int ldab = 4;
        int ldafb = 4;
        int ldb = 3;
        int ldx = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        int iwork[3] = {0, 0, 0};
        double ab[12];
        double afb[12] = {0.0};
        double r_vec[3] = {0.0, 0.0, 0.0};
        double c_vec[3] = {0.0, 0.0, 0.0};
        double b1[3] = {6.0, 15.0, 24.0};
        double x1[3] = {0.0, 0.0, 0.0};
        double b2[3] = {7.0, 0.0, 3.0};
        double x2[3] = {0.0, 0.0, 0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[9] = {0.0};

        fill_reference_band(ab);
        dgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b1, &ldb, x1,
                &ldx, &rcond, ferr, berr, work, iwork, &info);

        fact = 'F';
        rcond = 0.0;
        ferr[0] = 0.0;
        berr[0] = 0.0;
        dgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b2, &ldb, x2,
                &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dgbsvx_ accepts a precomputed factorization");
        ASSERT_EQ_DBL(x2[0], 2.0, 1.0e-12, "dgbsvx_ reuses the factorization for x[0]");
        ASSERT_EQ_DBL(x2[1], -1.0, 1.0e-12, "dgbsvx_ reuses the factorization for x[1]");
        ASSERT_EQ_DBL(x2[2], 1.0, 1.0e-12, "dgbsvx_ reuses the factorization for x[2]");
    }

    TEST_CASE("Quick-returns when there are no equations");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = 'Q';
        int n = 0;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 4;
        int ldafb = 4;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        int ipiv[1] = {0};
        int iwork[1] = {0};
        double ab[4] = {0.0, 0.0, 4.0, 0.0};
        double afb[4] = {0.0, 0.0, 0.0, 0.0};
        double r_vec[1] = {0.0};
        double c_vec[1] = {0.0};
        double b[1] = {8.0};
        double x[1] = {9.0};
        double rcond = 5.0;
        double ferr[1] = {4.0};
        double berr[1] = {3.0};
        double work[3] = {2.0, 0.0, 0.0};

        dgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dgbsvx_ quick-return succeeds");
        ASSERT_EQ_DBL(x[0], 9.0, 0.0, "dgbsvx_ leaves X unchanged on quick return");
        ASSERT_EQ_DBL(rcond, 5.0, 0.0, "dgbsvx_ leaves RCOND unchanged on quick return");
        ASSERT_EQ_DBL(ferr[0], 4.0, 0.0, "dgbsvx_ leaves FERR unchanged on quick return");
        ASSERT_EQ_DBL(berr[0], 3.0, 0.0, "dgbsvx_ leaves BERR unchanged on quick return");
        ASSERT_TRUE(equed == 'Q', "dgbsvx_ leaves EQUED unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_dgbsvx_basic();
    print_test_summary("dgbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
