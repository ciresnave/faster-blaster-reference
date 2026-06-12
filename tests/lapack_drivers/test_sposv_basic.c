
/* Deterministic tests for sposv_. */
#include "../test_common.h"

extern void sposv_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);

static void fill_spd_lower(float *a) {
    a[0] = 4.0F;
    a[1] = 1.0F;
    a[2] = 0.0F;
    a[3] = 5.0F;
}

static void test_sposv_basic(void) {
    TEST_SUITE("sposv_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite system");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        float a[4];
        float b[2] = {6.0F, 11.0F};

        fill_spd_lower(a);
        sposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "sposv_ returns success");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-5F, "sposv_ solves x[0]");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "sposv_ solves x[1]");
    }

    TEST_CASE("Reports a non-SPD matrix during Cholesky factorization");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        float a[4] = {1.0F, 2.0F, 0.0F, 1.0F};
        float b[2] = {7.0F, 3.0F};

        sposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "sposv_ reports the failing second pivot");
        ASSERT_EQ_FLT(b[0], 7.0F, 0.0F, "sposv_ leaves B[0] unchanged on factorization failure");
        ASSERT_EQ_FLT(b[1], 3.0F, 0.0F, "sposv_ leaves B[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 1;
        int info = 0;
        float a[4];
        float b[2] = {123.0F, -7.0F};

        fill_spd_lower(a);
        sposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "sposv_ reports an invalid leading dimension for B");
        ASSERT_EQ_FLT(b[0], 123.0F, 0.0F, "sposv_ leaves B[0] unchanged on validation failure");
        ASSERT_EQ_FLT(b[1], -7.0F, 0.0F, "sposv_ leaves B[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_sposv_basic();
    print_test_summary("sposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
