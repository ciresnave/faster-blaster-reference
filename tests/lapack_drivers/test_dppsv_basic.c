/* Deterministic tests for dppsv_. */
#include "../test_common.h"

extern void dppsv_(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);

static void test_dppsv_basic(void) {
    TEST_SUITE("dppsv_ basic");

    TEST_CASE("Solves a 2x2 upper-packed SPD system");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double ap[3] = {4.0, 1.0, 3.0};
        double b[2] = {6.0, 7.0};

        dppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dppsv_ returns success");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dppsv_ solves x[0]");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dppsv_ solves x[1]");
    }

    TEST_CASE("Reports the first non-positive pivot for a non-SPD packed matrix");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        double ap[3] = {1.0, 2.0, 1.0};
        double b[2] = {7.0, 3.0};

        dppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "dppsv_ reports the failing second pivot");
        ASSERT_EQ_DBL(b[0], 7.0, 0.0, "dppsv_ leaves B[0] unchanged on factorization failure");
        ASSERT_EQ_DBL(b[1], 3.0, 0.0, "dppsv_ leaves B[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects an invalid UPLO selector");
    {
        char uplo = 'X';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = 0;
        double ap[3] = {4.0, 1.0, 3.0};
        double b[2] = {123.0, -7.0};

        dppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, -1, "dppsv_ reports an invalid UPLO selector");
        ASSERT_EQ_DBL(b[0], 123.0, 0.0, "dppsv_ leaves B[0] unchanged on validation failure");
        ASSERT_EQ_DBL(b[1], -7.0, 0.0, "dppsv_ leaves B[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_dppsv_basic();
    print_test_summary("dppsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
