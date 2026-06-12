
/* Deterministic tests for sposvx_. */
#include "../test_common.h"

extern void sposvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, char *equed,
                    float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr,
                    float *work, int *iwork, int *info);

static void fill_spd_lower(float *a) {
    a[0] = 4.0F;
    a[1] = 1.0F;
    a[2] = 0.0F;
    a[3] = 5.0F;
}

static void test_sposvx_basic(void) {
    TEST_SUITE("sposvx_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite system with a fresh factorization");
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
        float a[4];
        float af[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float b[2] = {6.0F, 11.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        sposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "sposvx_ returns success");
        ASSERT_TRUE(equed == 'N', "sposvx_ leaves EQUED as N when no equilibration is requested");
        ASSERT_EQ_FLT(s[0], 1.0F, 0.0F, "sposvx_ initializes S[0] to 1 without equilibration");
        ASSERT_EQ_FLT(s[1], 1.0F, 0.0F, "sposvx_ initializes S[1] to 1 without equilibration");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "sposvx_ solves x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0e-5F, "sposvx_ solves x[1]");
        ASSERT_TRUE(rcond > 0.0F, "sposvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "sposvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0F, "sposvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "sposvx_ reports a nonnegative backward error estimate");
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
        float a[4];
        float af[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float s[2] = {1.0F, 1.0F};
        float b1[2] = {6.0F, 11.0F};
        float x1[2] = {0.0F, 0.0F};
        float b2[2] = {8.5F, 4.5F};
        float x2[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        sposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b1, &ldb, x1, &ldx, &rcond, ferr, berr, work,
                iwork, &info);

        fact = 'F';
        rcond = 0.0F;
        ferr[0] = 0.0F;
        berr[0] = 0.0F;
        sposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b2, &ldb, x2, &ldx, &rcond, ferr, berr, work,
                iwork, &info);

        ASSERT_EQ_INT(info, 0, "sposvx_ accepts a precomputed factorization");
        ASSERT_EQ_FLT(x2[0], 2.0F, 1.0e-5F, "sposvx_ reuses the factorization for x[0]");
        ASSERT_EQ_FLT(x2[1], 0.5F, 1.0e-5F, "sposvx_ reuses the factorization for x[1]");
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
        float a[4];
        float af[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float b[2] = {6.0F, 11.0F};
        float x[2] = {123.0F, -7.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        fill_spd_lower(a);
        sposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, &rcond, ferr, berr, work,
                iwork, &info);

        ASSERT_EQ_INT(info, -12, "sposvx_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "sposvx_ leaves X[0] unchanged on error");
        ASSERT_EQ_FLT(x[1], -7.0F, 0.0F, "sposvx_ leaves X[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_sposvx_basic();
    print_test_summary("sposvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
