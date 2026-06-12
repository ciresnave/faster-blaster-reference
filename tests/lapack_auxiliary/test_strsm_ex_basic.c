/* Focused tests for strsm_ex_. */
#include "../test_common.h"

extern void strsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, float *alpha, float *a, int *lda, float *b, int *ldb, int *info);

static void test_strsm_ex_basic(void) {
    TEST_SUITE("strsm_ex_ basic");

    TEST_CASE("solves left lower non-unit system");
    {
        char side = 'L';
        char uplo = 'L';
        char transa = 'N';
        char diag = 'N';
        int m = 2;
        int n = 1;
        float alpha = 1.0F;
        float a[4] = {2.0F, 3.0F, 0.0F, 4.0F};
        int lda = 2;
        float b[2] = {2.0F, 11.0F};
        int ldb = 2;
        int info = -1;

        strsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "left solve info");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-6F, "x0");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-6F, "x1");
    }

    TEST_CASE("solves right upper system and transpose with unit diagonal");
    {
        char side = 'R';
        char uplo = 'U';
        char transa = 'N';
        char diag = 'N';
        int m = 2;
        int n = 2;
        float alpha = 1.0F;
        float a[4] = {2.0F, 0.0F, 3.0F, 4.0F};
        int lda = 2;
        float b[4] = {2.0F, 6.0F, 11.0F, 25.0F};
        int ldb = 2;
        int info = -1;

        strsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "right solve info");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-6F, "right x00");
        ASSERT_EQ_FLT(b[1], 3.0F, 1.0e-6F, "right x10");
        ASSERT_EQ_FLT(b[2], 2.0F, 1.0e-6F, "right x01");
        ASSERT_EQ_FLT(b[3], 4.0F, 1.0e-6F, "right x11");

        side = 'L';
        uplo = 'U';
        transa = 'T';
        diag = 'U';
        n = 1;
        float a_unit[4] = {9.0F, 0.0F, 3.0F, 8.0F};
        float b_unit[2] = {2.0F, 10.0F};

        strsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a_unit, &lda, b_unit, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "transpose unit info");
        ASSERT_EQ_FLT(b_unit[0], 2.0F, 1.0e-6F, "unit x0");
        ASSERT_EQ_FLT(b_unit[1], 4.0F, 1.0e-6F, "unit x1");
    }

    TEST_CASE("handles alpha zero, zero size, and singular diagonals");
    {
        char side = 'L';
        char uplo = 'L';
        char transa = 'N';
        char diag = 'N';
        int m = 2;
        int n = 2;
        float alpha = 0.0F;
        float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int lda = 2;
        float b[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        int ldb = 2;
        int info = -1;

        strsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "alpha zero info");
        ASSERT_EQ_FLT(b[0], 0.0F, 0.0F, "alpha zero b0");
        ASSERT_EQ_FLT(b[1], 0.0F, 0.0F, "alpha zero b1");
        ASSERT_EQ_FLT(b[2], 0.0F, 0.0F, "alpha zero b2");
        ASSERT_EQ_FLT(b[3], 0.0F, 0.0F, "alpha zero b3");

        m = 0;
        n = 0;
        lda = 1;
        ldb = 1;
        info = -1;
        strsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");

        m = 2;
        n = 1;
        alpha = 1.0F;
        lda = 2;
        ldb = 2;
        float a_sing[4] = {1.0F, 2.0F, 0.0F, 0.0F};
        float b_sing[2] = {1.0F, 2.0F};
        strsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a_sing, &lda, b_sing, &ldb, &info);
        ASSERT_EQ_INT(info, 2, "singular diagonal info");
    }
}

int main(void) {
    test_strsm_ex_basic();
    print_test_summary("strsm_ex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
