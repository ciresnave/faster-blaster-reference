/* Deterministic tests for spbsv_. */
#include "../test_common.h"

extern void spbsv_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);

static void test_spbsv_basic(void) {
    TEST_SUITE("spbsv_ basic");

    TEST_CASE("Solves a 2x2 upper-stored banded SPD system");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int info = -1;
        float ab[4] = {0.0F, 4.0F, 1.0F, 3.0F};
        float b[2] = {6.0F, 7.0F};

        spbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "spbsv_ returns success");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "spbsv_ solves x[0]");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "spbsv_ solves x[1]");
    }

    TEST_CASE("Reports the first non-positive pivot for a non-SPD banded matrix");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int info = -1;
        float ab[4] = {0.0F, 1.0F, 2.0F, 1.0F};
        float b[2] = {7.0F, 3.0F};

        spbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "spbsv_ reports the failing second pivot");
        ASSERT_EQ_FLT(b[0], 7.0F, 0.0F, "spbsv_ leaves B[0] unchanged on factorization failure");
        ASSERT_EQ_FLT(b[1], 3.0F, 0.0F, "spbsv_ leaves B[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects an undersized band-storage leading dimension");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 1;
        int ldb = 2;
        int info = 0;
        float ab[4] = {0.0F, 4.0F, 1.0F, 3.0F};
        float b[2] = {123.0F, -7.0F};

        spbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, -6, "spbsv_ reports an invalid band-storage leading dimension");
        ASSERT_EQ_FLT(b[0], 123.0F, 0.0F, "spbsv_ leaves B[0] unchanged on validation failure");
        ASSERT_EQ_FLT(b[1], -7.0F, 0.0F, "spbsv_ leaves B[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_spbsv_basic();
    print_test_summary("spbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
