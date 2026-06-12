/* Deterministic tests for sspsv_. */
#include "../test_common.h"

extern void sspsv_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);

static void test_sspsv_basic(void) {
    TEST_SUITE("sspsv_ basic");

    TEST_CASE("Solves a 2x2 packed symmetric system through the lower-storage path");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {6.0F, 7.0F};

        sspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sspsv_ returns success");
        ASSERT_EQ_INT(ipiv[0], 1, "sspsv_ keeps the first pivot in place");
        ASSERT_EQ_INT(ipiv[1], 2, "sspsv_ keeps the second pivot in place");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "sspsv_ solves b[0]");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "sspsv_ solves b[1]");
    }

    TEST_CASE("Reports a singular packed factorization failure");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ldb = 1;
        int info = -1;
        int ipiv[1] = {0};
        float ap[1] = {0.0F};
        float b[1] = {7.0F};

        sspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, 1, "sspsv_ reports the failing first pivot");
        ASSERT_EQ_FLT(b[0], 7.0F, 0.0F, "sspsv_ leaves B unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {123.0F, 5.0F};

        sspsv_(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "sspsv_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(b[0], 123.0F, 0.0F, "sspsv_ leaves B[0] unchanged on error");
        ASSERT_EQ_FLT(b[1], 5.0F, 0.0F, "sspsv_ leaves B[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_sspsv_basic();
    print_test_summary("sspsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
