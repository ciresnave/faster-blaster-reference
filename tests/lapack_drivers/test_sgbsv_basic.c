/* Deterministic tests for sgbsv_. */
#include "../test_common.h"

extern void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);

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

static void test_sgbsv_basic(void) {
    TEST_SUITE("sgbsv_ basic");

    TEST_CASE("Solves a 3x3 real banded system");
    {
        int n = 3;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 4;
        int ldb = 3;
        int info = -1;
        int ipiv[3] = {0, 0, 0};
        float ab[12];
        float b[3] = {6.0F, 15.0F, 24.0F};

        fill_reference_band(ab);
        sgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sgbsv_ returns success");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-4F, "sgbsv_ solves x[0]");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-4F, "sgbsv_ solves x[1]");
        ASSERT_EQ_FLT(b[2], 3.0F, 1.0e-4F, "sgbsv_ solves x[2]");
        ASSERT_TRUE(ipiv[0] >= 1, "sgbsv_ writes pivot data");
    }

    TEST_CASE("Quick-returns when there are no equations");
    {
        int n = 0;
        int kl = 1;
        int ku = 1;
        int nrhs = 1;
        int ldab = 4;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {77};
        float ab[4] = {9.0F, 8.0F, 7.0F, 6.0F};
        float b[1] = {123.0F};

        sgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sgbsv_ quick-return succeeds");
        ASSERT_EQ_FLT(b[0], 123.0F, 0.0F, "sgbsv_ leaves B unchanged on quick return");
        ASSERT_EQ_INT(ipiv[0], 77, "sgbsv_ leaves pivot data unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_sgbsv_basic();
    print_test_summary("sgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
