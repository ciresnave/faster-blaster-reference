
/* Deterministic tests for sgtsv_. */
#include "../test_common.h"

extern void sgtsv_(int *n, int *nrhs, float *dl, float *d, float *du, float *b, int *ldb, int *info);

static void test_sgtsv_basic(void) {
    TEST_SUITE("sgtsv_ basic");

    TEST_CASE("Solves a 2x2 real tridiagonal system");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float dl[1] = {1.0F};
        float d[2] = {4.0F, 3.0F};
        float du[1] = {1.0F};
        float b[2] = {5.0F, 4.0F};

        sgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sgtsv_ returns success");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "sgtsv_ computes x[0]");
        ASSERT_EQ_FLT(b[1], 1.0F, 1.0e-5F, "sgtsv_ computes x[1]");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        float dl[1] = {1.0F};
        float d[2] = {4.0F, 3.0F};
        float du[1] = {1.0F};
        float b[2] = {5.0F, 4.0F};

        sgtsv_(&n, &nrhs, dl, d, du, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "sgtsv_ reports an invalid leading dimension");
        ASSERT_EQ_FLT(b[0], 5.0F, 0.0F, "sgtsv_ leaves the first RHS entry unchanged on error");
        ASSERT_EQ_FLT(b[1], 4.0F, 0.0F, "sgtsv_ leaves the second RHS entry unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_sgtsv_basic();
    print_test_summary("sgtsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
