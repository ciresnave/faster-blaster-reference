/* Deterministic tests for sppsvx_. */
#include "../test_common.h"

extern void sppsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, char *equed, float *s, float *b,
                    int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork,
                    int *info);

static void test_sppsvx_basic(void) {
    TEST_SUITE("sppsvx_ basic");

    TEST_CASE("Solves a 2x2 upper-packed SPD system with a fresh factorization");
    {
        char fact = 'N';
        char uplo = 'U';
        char equed = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {0.0F, 0.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float b[2] = {6.0F, 7.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        sppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sppsvx_ returns success");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "sppsvx_ solves x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0e-5F, "sppsvx_ solves x[1]");
        ASSERT_EQ_FLT(b[0], 6.0F, 0.0F, "sppsvx_ leaves B[0] unchanged");
        ASSERT_EQ_FLT(b[1], 7.0F, 0.0F, "sppsvx_ leaves B[1] unchanged");
        ASSERT_EQ_INT(equed, 'N', "sppsvx_ reports no equilibration for the basic case");
        ASSERT_TRUE(rcond > 0.0F, "sppsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "sppsvx_ keeps the reciprocal condition estimate bounded");
        ASSERT_TRUE(ferr[0] >= 0.0F, "sppsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "sppsvx_ reports a nonnegative backward error estimate");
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
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {0.0F, 0.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float b[2] = {6.0F, 7.0F};
        float x[2] = {123.0F, -7.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        sppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, -10, "sppsvx_ reports an invalid RHS leading dimension");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "sppsvx_ leaves X[0] unchanged on validation failure");
        ASSERT_EQ_FLT(x[1], -7.0F, 0.0F, "sppsvx_ leaves X[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_sppsvx_basic();
    print_test_summary("sppsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
