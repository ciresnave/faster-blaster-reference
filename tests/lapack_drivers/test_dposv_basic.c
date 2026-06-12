
/* Deterministic tests for dposv_. */
#include "../test_common.h"

extern void dposv_(char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info);

static void fill_spd_lower(double *a) {
    a[0] = 4.0;
    a[1] = 1.0;
    a[2] = 0.0;
    a[3] = 5.0;
}

static void test_dposv_basic(void) {
    TEST_SUITE("dposv_ basic");

    TEST_CASE("Solves a 2x2 symmetric positive definite system");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        double a[4];
        double b[2] = {6.0, 11.0};

        fill_spd_lower(a);
        dposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dposv_ returns success");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dposv_ solves x[0]");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dposv_ solves x[1]");
    }

    TEST_CASE("Reports a non-SPD matrix during Cholesky factorization");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        double a[4] = {1.0, 2.0, 0.0, 1.0};
        double b[2] = {7.0, 3.0};

        dposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "dposv_ reports the failing second pivot");
        ASSERT_EQ_DBL(b[0], 7.0, 0.0, "dposv_ leaves B[0] unchanged on factorization failure");
        ASSERT_EQ_DBL(b[1], 3.0, 0.0, "dposv_ leaves B[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 1;
        int info = 0;
        double a[4];
        double b[2] = {123.0, -7.0};

        fill_spd_lower(a);
        dposv_(&uplo, &n, &nrhs, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, -7, "dposv_ reports an invalid leading dimension for B");
        ASSERT_EQ_DBL(b[0], 123.0, 0.0, "dposv_ leaves B[0] unchanged on validation failure");
        ASSERT_EQ_DBL(b[1], -7.0, 0.0, "dposv_ leaves B[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_dposv_basic();
    print_test_summary("dposv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
