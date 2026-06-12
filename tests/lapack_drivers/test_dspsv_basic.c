/* Deterministic tests for dspsv_. */
#include "../test_common.h"

extern void dspsv_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);

static void test_dspsv_basic(void) {
    TEST_SUITE("dspsv_ basic");

    TEST_CASE("Solves a 2x2 packed symmetric system through the lower-storage path");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double b[2] = {6.0, 7.0};

        dspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dspsv_ returns success");
        ASSERT_EQ_INT(ipiv[0], 1, "dspsv_ keeps the first pivot in place");
        ASSERT_EQ_INT(ipiv[1], 2, "dspsv_ keeps the second pivot in place");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dspsv_ solves b[0]");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dspsv_ solves b[1]");
    }

    TEST_CASE("Reports a singular packed factorization failure");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {0};
        double ap[1] = {0.0};
        double b[1] = {7.0};

        dspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 1, "dspsv_ reports the failing first pivot");
        ASSERT_EQ_DBL(b[0], 7.0, 0.0, "dspsv_ leaves B unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double b[2] = {123.0, 5.0};

        dspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "dspsv_ reports an invalid leading dimension for B");
        ASSERT_EQ_DBL(b[0], 123.0, 0.0, "dspsv_ leaves B[0] unchanged on error");
        ASSERT_EQ_DBL(b[1], 5.0, 0.0, "dspsv_ leaves B[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_dspsv_basic();
    print_test_summary("dspsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
