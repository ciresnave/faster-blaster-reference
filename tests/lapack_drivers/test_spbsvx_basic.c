/* Deterministic tests for spbsvx_. */
#include "../test_common.h"

extern void spbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb,
                    char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr,
                    float *berr, float *work, int *iwork, int *info);

static void test_spbsvx_basic(void) {
    TEST_SUITE("spbsvx_ basic");

    TEST_CASE("Solves a 2x2 upper-stored banded SPD system with a fresh factorization");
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
        float ab[4] = {0.0F, 4.0F, 1.0F, 3.0F};
        float afb[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float b[2] = {6.0F, 7.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        spbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "spbsvx_ returns success");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "spbsvx_ solves x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0e-5F, "spbsvx_ solves x[1]");
        ASSERT_EQ_FLT(b[0], 6.0F, 0.0F, "spbsvx_ leaves B[0] unchanged");
        ASSERT_EQ_FLT(b[1], 7.0F, 0.0F, "spbsvx_ leaves B[1] unchanged");
        ASSERT_EQ_INT(equed, 'N', "spbsvx_ reports no equilibration for the basic case");
        ASSERT_TRUE(rcond > 0.0F, "spbsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "spbsvx_ keeps the reciprocal condition estimate bounded");
        ASSERT_TRUE(ferr[0] >= 0.0F, "spbsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "spbsvx_ reports a nonnegative backward error estimate");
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
        float ab[4] = {0.0F, 4.0F, 1.0F, 3.0F};
        float afb[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float b[2] = {6.0F, 7.0F};
        float x[2] = {123.0F, -7.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        spbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr,
                work, iwork, &info);

        ASSERT_EQ_INT(info, -13, "spbsvx_ reports an invalid RHS leading dimension");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "spbsvx_ leaves X[0] unchanged on validation failure");
        ASSERT_EQ_FLT(x[1], -7.0F, 0.0F, "spbsvx_ leaves X[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_spbsvx_basic();
    print_test_summary("spbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
