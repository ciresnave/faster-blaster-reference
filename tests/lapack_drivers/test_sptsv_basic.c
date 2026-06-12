/* Deterministic tests for sptsv_. */
#include "../test_common.h"

extern void sptsv_(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info);

static void test_sptsv_basic(void) {
    TEST_SUITE("sptsv_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite tridiagonal system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {1.0F};
        float b[2] = {6.0F, 11.0F};

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sptsv_ returns success");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "sptsv_ solves x[0]");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "sptsv_ solves x[1]");
    }

    TEST_CASE("Reports the first non-positive pivot in a non-SPD system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float d[2] = {1.0F, 1.0F};
        float e[1] = {2.0F};
        float b[2] = {7.0F, 3.0F};

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "sptsv_ reports the failing second pivot");
        ASSERT_EQ_FLT(b[0], 7.0F, 0.0F, "sptsv_ leaves B[0] unchanged on factorization failure");
        ASSERT_EQ_FLT(b[1], 3.0F, 0.0F, "sptsv_ leaves B[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {1.0F};
        float b[2] = {123.0F, -7.0F};

        sptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, -6, "sptsv_ reports an invalid leading dimension");
        ASSERT_EQ_FLT(b[0], 123.0F, 0.0F, "sptsv_ leaves B[0] unchanged on validation failure");
        ASSERT_EQ_FLT(b[1], -7.0F, 0.0F, "sptsv_ leaves B[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_sptsv_basic();
    print_test_summary("sptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
