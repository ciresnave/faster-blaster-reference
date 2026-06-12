/* Focused tests for dtrsm_ex_. */
#include "../test_common.h"

extern void dtrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double *alpha, double *a, int *lda, double *b, int *ldb, int *info);

static void test_dtrsm_ex_basic(void) {
    TEST_SUITE("dtrsm_ex_ basic");

    TEST_CASE("solves left lower and right upper systems");
    {
        char side = 'L';
        char uplo = 'L';
        char transa = 'N';
        char diag = 'N';
        int m = 2;
        int n = 1;
        double alpha = 1.0;
        double a[4] = {2.0, 3.0, 0.0, 4.0};
        int lda = 2;
        double b[2] = {2.0, 11.0};
        int ldb = 2;
        int info = -1;

        dtrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "left solve info");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "left x0");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "left x1");

        side = 'R';
        uplo = 'U';
        n = 2;
        double a_right[4] = {2.0, 0.0, 3.0, 4.0};
        double b_right[4] = {2.0, 6.0, 11.0, 25.0};
        dtrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a_right, &lda, b_right, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "right solve info");
        ASSERT_EQ_DBL(b_right[0], 1.0, 1.0e-12, "right x00");
        ASSERT_EQ_DBL(b_right[1], 3.0, 1.0e-12, "right x10");
        ASSERT_EQ_DBL(b_right[2], 2.0, 1.0e-12, "right x01");
        ASSERT_EQ_DBL(b_right[3], 4.0, 1.0e-12, "right x11");
    }

    TEST_CASE("supports transpose unit solve and validation errors");
    {
        char side = 'L';
        char uplo = 'U';
        char transa = 'T';
        char diag = 'U';
        int m = 2;
        int n = 1;
        double alpha = 1.0;
        double a[4] = {9.0, 0.0, 3.0, 8.0};
        int lda = 2;
        double b[2] = {2.0, 10.0};
        int ldb = 2;
        int info = -1;

        dtrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "transpose info");
        ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "transpose x0");
        ASSERT_EQ_DBL(b[1], 4.0, 1.0e-12, "transpose x1");

        side = 'X';
        dtrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "invalid side");

        side = 'L';
        lda = 1;
        dtrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -9, "invalid lda");
    }

    TEST_CASE("handles alpha zero, zero size, and singular diagonals");
    {
        char side = 'L';
        char uplo = 'L';
        char transa = 'N';
        char diag = 'N';
        int m = 2;
        int n = 2;
        double alpha = 0.0;
        double a[4] = {1.0, 0.0, 0.0, 1.0};
        int lda = 2;
        double b[4] = {1.0, 2.0, 3.0, 4.0};
        int ldb = 2;
        int info = -1;

        dtrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "alpha zero info");
        ASSERT_EQ_DBL(b[0], 0.0, 0.0, "alpha zero b0");
        ASSERT_EQ_DBL(b[1], 0.0, 0.0, "alpha zero b1");
        ASSERT_EQ_DBL(b[2], 0.0, 0.0, "alpha zero b2");
        ASSERT_EQ_DBL(b[3], 0.0, 0.0, "alpha zero b3");

        m = 0;
        n = 0;
        lda = 1;
        ldb = 1;
        info = -1;
        dtrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");

        m = 2;
        n = 1;
        alpha = 1.0;
        lda = 2;
        ldb = 2;
        double a_sing[4] = {1.0, 2.0, 0.0, 0.0};
        double b_sing[2] = {1.0, 2.0};
        dtrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a_sing, &lda, b_sing, &ldb, &info);
        ASSERT_EQ_INT(info, 2, "singular diagonal info");
    }
}

int main(void) {
    test_dtrsm_ex_basic();
    print_test_summary("dtrsm_ex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
