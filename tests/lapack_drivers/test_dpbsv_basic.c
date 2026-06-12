/* Deterministic tests for dpbsv_. */
#include "../test_common.h"

extern void dpbsv_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);

static void test_dpbsv_basic(void) {
    TEST_SUITE("dpbsv_ basic");

    TEST_CASE("Solves a 2x2 upper-stored banded SPD system");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int info = -1;
        double ab[4] = {0.0, 4.0, 1.0, 3.0};
        double b[2] = {6.0, 7.0};

        dpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "dpbsv_ returns success");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "dpbsv_ solves x[0]");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dpbsv_ solves x[1]");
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
        double ab[4] = {0.0, 1.0, 2.0, 1.0};
        double b[2] = {7.0, 3.0};

        dpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "dpbsv_ reports the failing second pivot");
        ASSERT_EQ_DBL(b[0], 7.0, 0.0, "dpbsv_ leaves B[0] unchanged on factorization failure");
        ASSERT_EQ_DBL(b[1], 3.0, 0.0, "dpbsv_ leaves B[1] unchanged on factorization failure");
    }

    TEST_CASE("Rejects a short right-hand-side leading dimension");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 1;
        int info = 0;
        double ab[4] = {0.0, 4.0, 1.0, 3.0};
        double b[2] = {123.0, -7.0};

        dpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, -8, "dpbsv_ reports an invalid RHS leading dimension");
        ASSERT_EQ_DBL(b[0], 123.0, 0.0, "dpbsv_ leaves B[0] unchanged on validation failure");
        ASSERT_EQ_DBL(b[1], -7.0, 0.0, "dpbsv_ leaves B[1] unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_dpbsv_basic();
    print_test_summary("dpbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
