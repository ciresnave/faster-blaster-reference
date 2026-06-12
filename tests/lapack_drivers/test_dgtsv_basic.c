
/* Deterministic tests for dgtsv_. */
#include "../test_common.h"

extern void dgtsv_(int *n, int *nrhs, double *dl, double *d, double *du, double *b, int *ldb, int *info);

static void test_dgtsv_basic(void) {
    TEST_SUITE("dgtsv_ basic");

    TEST_CASE("Solves a 2x2 real tridiagonal system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double dl[1] = {1.0};
        double d[2] = {4.0, 3.0};
        double du[1] = {1.0};
        double b[2] = {5.0, 4.0};

        dgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dgtsv_ returns success");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dgtsv_ computes x[0]");
        ASSERT_EQ_DBL(b[1], 1.0, 1.0e-12, "dgtsv_ computes x[1]");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        double dl[1] = {1.0};
        double d[2] = {4.0, 3.0};
        double du[1] = {1.0};
        double b[2] = {5.0, 4.0};

        dgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "dgtsv_ reports an invalid leading dimension");
        ASSERT_EQ_DBL(b[0], 5.0, 0.0, "dgtsv_ leaves the first RHS entry unchanged on error");
        ASSERT_EQ_DBL(b[1], 4.0, 0.0, "dgtsv_ leaves the second RHS entry unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_dgtsv_basic();
    print_test_summary("dgtsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
