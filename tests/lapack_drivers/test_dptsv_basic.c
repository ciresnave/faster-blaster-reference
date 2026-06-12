/* Deterministic tests for dptsv_. */
#include "../test_common.h"

extern void dptsv_(int *n, int *nrhs, double *d, double *e, double *b, int *ldb, int *info);

static void test_dptsv_basic(void) {
    TEST_SUITE("dptsv_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite tridiagonal system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double d[2] = {4.0, 5.0};
        double e[1] = {1.0};
        double b[2] = {6.0, 11.0};

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dptsv_ returns success");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dptsv_ solves x[0]");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dptsv_ solves x[1]");
    }

    TEST_CASE("Reports the first non-positive pivot in a non-SPD system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double d[2] = {1.0, 1.0};
        double e[1] = {2.0};
        double b[2] = {7.0, 3.0};

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "dptsv_ reports the failing second pivot");
        ASSERT_EQ_DBL(b[0], 7.0, 0.0, "dptsv_ leaves B[0] unchanged on factorization failure");
        ASSERT_EQ_DBL(b[1], 3.0, 0.0, "dptsv_ leaves B[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        double d[2] = {4.0, 5.0};
        double e[1] = {1.0};
        double b[2] = {123.0, -7.0};

        dptsv_(&n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(info, -6, "dptsv_ reports an invalid leading dimension");
        ASSERT_EQ_DBL(b[0], 123.0, 0.0, "dptsv_ leaves B[0] unchanged on validation failure");
        ASSERT_EQ_DBL(b[1], -7.0, 0.0, "dptsv_ leaves B[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_dptsv_basic();
    print_test_summary("dptsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
