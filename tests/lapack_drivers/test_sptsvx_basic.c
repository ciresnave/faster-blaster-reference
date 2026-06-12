/* Deterministic tests for sptsvx_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sptsvx_basic(void) {
    TEST_SUITE("sptsvx_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite tridiagonal system with a fresh factorization");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {1.0F};
        float df[2] = {0.0F, 0.0F};
        float ef[1] = {0.0F};
        float b[2] = {6.0F, 11.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        sptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &info);

        ASSERT_EQ_INT(info, 0, "sptsvx_ returns success");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "sptsvx_ solves x[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0e-5F, "sptsvx_ solves x[1]");
        ASSERT_EQ_FLT(b[0], 6.0F, 0.0F, "sptsvx_ leaves B[0] unchanged");
        ASSERT_EQ_FLT(b[1], 11.0F, 0.0F, "sptsvx_ leaves B[1] unchanged");
        ASSERT_TRUE(rcond > 0.0F, "sptsvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(rcond <= 1.0F, "sptsvx_ bounds the reciprocal condition estimate");
        ASSERT_TRUE(ferr[0] >= 0.0F, "sptsvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(berr[0] >= 0.0F, "sptsvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Reuses a caller-supplied factorization");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {1.0F};
        float df[2] = {0.0F, 0.0F};
        float ef[1] = {0.0F};
        float b1[2] = {6.0F, 11.0F};
        float x1[2] = {0.0F, 0.0F};
        float b2[2] = {8.5F, 4.5F};
        float x2[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        sptsvx_(&fact, &n, &nrhs, d, e, df, ef, b1, &ldb, x1, &ldx, &rcond, ferr, berr, work, &info);

        fact = 'F';
        rcond = 0.0F;
        ferr[0] = 0.0F;
        berr[0] = 0.0F;
        sptsvx_(&fact, &n, &nrhs, d, e, df, ef, b2, &ldb, x2, &ldx, &rcond, ferr, berr, work, &info);

        ASSERT_EQ_INT(info, 0, "sptsvx_ accepts a precomputed factorization");
        ASSERT_EQ_FLT(x2[0], 2.0F, 1.0e-5F, "sptsvx_ reuses the factorization for x[0]");
        ASSERT_EQ_FLT(x2[1], 0.5F, 1.0e-5F, "sptsvx_ reuses the factorization for x[1]");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char fact = 'N';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int ldx = 2;
        int info = 0;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {1.0F};
        float df[2] = {0.0F, 0.0F};
        float ef[1] = {0.0F};
        float b[2] = {6.0F, 11.0F};
        float x[2] = {123.0F, -7.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[2] = {0.0F, 0.0F};

        sptsvx_(&fact, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx, &rcond, ferr, berr, work, &info);

        ASSERT_EQ_INT(info, -9, "sptsvx_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(x[0], 123.0F, 0.0F, "sptsvx_ leaves X[0] unchanged on error");
        ASSERT_EQ_FLT(x[1], -7.0F, 0.0F, "sptsvx_ leaves X[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_sptsvx_basic();
    print_test_summary("sptsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
