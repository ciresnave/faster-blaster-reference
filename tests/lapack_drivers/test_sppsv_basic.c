/* Deterministic tests for sppsv_. */
#include "../test_common.h"

extern void sppsv_(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);

static void test_sppsv_basic(void) {
    TEST_SUITE("sppsv_ basic");

    TEST_CASE("Solves a 2x2 upper-packed SPD system");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {6.0F, 7.0F};

        sppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sppsv_ returns success");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "sppsv_ solves x[0]");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "sppsv_ solves x[1]");
    }

    TEST_CASE("Reports the first non-positive pivot for a non-SPD packed matrix");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int info = -1;
        float ap[3] = {1.0F, 2.0F, 1.0F};
        float b[2] = {7.0F, 3.0F};

        sppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "sppsv_ reports the failing second pivot");
        ASSERT_EQ_FLT(b[0], 7.0F, 0.0F, "sppsv_ leaves B[0] unchanged on factorization failure");
        ASSERT_EQ_FLT(b[1], 3.0F, 0.0F, "sppsv_ leaves B[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        int ldb = 1;
        int info = 0;
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float b[2] = {123.0F, -7.0F};

        sppsv_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(info, -6, "sppsv_ reports an invalid RHS leading dimension");
        ASSERT_EQ_FLT(b[0], 123.0F, 0.0F, "sppsv_ leaves B[0] unchanged on validation failure");
        ASSERT_EQ_FLT(b[1], -7.0F, 0.0F, "sppsv_ leaves B[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_sppsv_basic();
    print_test_summary("sppsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
