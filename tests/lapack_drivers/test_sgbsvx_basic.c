/* Deterministic tests for sgbsvx_. */
#include "../test_common.h"

extern void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb,
                    int *ldafb, int *ipiv, char *equed, float *r_vec, float *c_vec, float *b, int *ldb, float *x,
                    int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);

static void fill_reference_band(float *ab) {
    memset(ab, 0, 12 * sizeof(float));
    ab[2] = 4.0F;
    ab[3] = 2.0F;
    ab[5] = 1.0F;
    ab[6] = 5.0F;
    ab[7] = 3.0F;
    ab[9] = 1.0F;
    ab[10] = 6.0F;
}

static void fill_scaled_diagonal_band(float *ab) {
    memset(ab, 0, 12 * sizeof(float));
    ab[2] = 1.0e-3F;
    ab[6] = 2.0F;
    ab[10] = 3000.0F;
}

static void test_sgbsvx_basic(void) {
    TEST_SUITE("sgbsvx_ basic");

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
        float ab[12];
        float afb[12] = {0.0F};
        float r_vec[3] = {0.0F, 0.0F, 0.0F};
        float c_vec[3] = {0.0F, 0.0F, 0.0F};
        float b[3] = {6.0F, 15.0F, 24.0F};
        float x[3] = {0.0F, 0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[9] = {0.0F};

        fill_reference_band(ab);
        sgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sgbsvx_ returns success");
        ASSERT_TRUE(equed == 'N', "sgbsvx_ leaves EQUED as N when no equilibration is requested");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-4F, "sgbsvx_ solves x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0e-4F, "sgbsvx_ solves x[1]");
        ASSERT_EQ_FLT(x[2], 3.0F, 1.0e-4F, "sgbsvx_ solves x[2]");
        ASSERT_TRUE(rcond > 0.0F, "sgbsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "sgbsvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0F, "sgbsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "sgbsvx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(work[0] > 0.0F, "sgbsvx_ stores a positive reciprocal pivot-growth estimate");
    }

    TEST_CASE("Equilibrates a badly scaled diagonal band system");
    {
        char fact = 'E';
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
        float ab[12];
        float afb[12] = {0.0F};
        float r_vec[3] = {0.0F, 0.0F, 0.0F};
        float c_vec[3] = {0.0F, 0.0F, 0.0F};
        float b[3] = {1.0e-3F, 2.0F, 3000.0F};
        float x[3] = {0.0F, 0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[9] = {0.0F};

        fill_scaled_diagonal_band(ab);
        sgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sgbsvx_ equilibrated solve succeeds");
        ASSERT_TRUE(equed == 'R', "sgbsvx_ reports row equilibration for a badly scaled diagonal system");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-4F, "sgbsvx_ recovers x[0] after equilibration");
        ASSERT_EQ_FLT(x[1], 1.0F, 1.0e-4F, "sgbsvx_ recovers x[1] after equilibration");
        ASSERT_EQ_FLT(x[2], 1.0F, 1.0e-3F, "sgbsvx_ recovers x[2] after equilibration");
        ASSERT_TRUE(r_vec[0] > r_vec[1], "sgbsvx_ computes row scales for equilibration");
    }

    TEST_CASE("Quick-returns when there are no right-hand sides");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = 'Q';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 0;
        int ldab = 4;
        int ldafb = 4;
        int ldb = 3;
        int ldx = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        int iwork[3] = {0, 0, 0};
        float ab[12];
        float afb[12] = {0.0F};
        float r_vec[3] = {0.0F, 0.0F, 0.0F};
        float c_vec[3] = {0.0F, 0.0F, 0.0F};
        float b[3] = {6.0F, 15.0F, 24.0F};
        float x[3] = {9.0F, 8.0F, 7.0F};
        float rcond = 5.0F;
        float ferr[1] = {4.0F};
        float berr[1] = {3.0F};
        float work[9] = {2.0F};

        fill_reference_band(ab);
        sgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x,
                &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sgbsvx_ quick-return succeeds");
        ASSERT_EQ_FLT(x[0], 9.0F, 0.0F, "sgbsvx_ leaves X unchanged on quick return");
        ASSERT_EQ_FLT(rcond, 5.0F, 0.0F, "sgbsvx_ leaves RCOND unchanged on quick return");
        ASSERT_EQ_FLT(ferr[0], 4.0F, 0.0F, "sgbsvx_ leaves FERR unchanged on quick return");
        ASSERT_EQ_FLT(berr[0], 3.0F, 0.0F, "sgbsvx_ leaves BERR unchanged on quick return");
        ASSERT_TRUE(equed == 'Q', "sgbsvx_ leaves EQUED unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_sgbsvx_basic();
    print_test_summary("sgbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
