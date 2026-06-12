/* Deterministic tests for dgbsv_. */
#include "../test_common.h"

extern void dgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb,
                   int *info);

static void fill_reference_band(double *ab) {
    memset(ab, 0, 12 * sizeof(double));
    ab[2] = 4.0;
    ab[3] = 2.0;
    ab[5] = 1.0;
    ab[6] = 5.0;
    ab[7] = 3.0;
    ab[9] = 1.0;
    ab[10] = 6.0;
}

static void test_dgbsv_basic(void) {
    TEST_SUITE("dgbsv_ basic");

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
        double ab[12];
        double b[3] = {6.0, 15.0, 24.0};

        fill_reference_band(ab);
        dgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dgbsv_ returns success");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dgbsv_ solves x[0]");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dgbsv_ solves x[1]");
        ASSERT_EQ_DBL(b[2], 3.0, 1.0e-12, "dgbsv_ solves x[2]");
        ASSERT_TRUE(ipiv[0] >= 1, "dgbsv_ writes pivot data");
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
        double ab[4] = {9.0, 8.0, 7.0, 6.0};
        double b[1] = {123.0};

        dgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dgbsv_ quick-return succeeds");
        ASSERT_EQ_DBL(b[0], 123.0, 0.0, "dgbsv_ leaves B unchanged on quick return");
        ASSERT_EQ_INT(ipiv[0], 77, "dgbsv_ leaves pivot data unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    test_dgbsv_basic();
    print_test_summary("dgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
