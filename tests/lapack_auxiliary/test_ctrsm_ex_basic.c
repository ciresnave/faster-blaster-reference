/* Focused tests for ctrsm_ex_. */
#include "../test_common.h"

extern void ctrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, float _Complex *alpha,
                      float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);

static void test_ctrsm_ex_basic(void) {
    TEST_SUITE("ctrsm_ex_ basic");

    TEST_CASE("solves left lower complex system and right upper row solve");
    {
        char side = 'L';
        char uplo = 'L';
        char transa = 'N';
        char diag = 'N';
        int m = 2;
        int n = 1;
        float _Complex alpha = csetf(1.0F, 0.0F);
        float _Complex a[4] = {csetf(2.0F, 0.0F), csetf(1.0F, 1.0F), csetf(0.0F, 0.0F), csetf(3.0F, 0.0F)};
        int lda = 2;
        float _Complex b[2] = {csetf(2.0F, 2.0F), csetf(6.0F, -1.0F)};
        int ldb = 2;
        int info = -1;

        ctrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "left solve info");
        ASSERT_TRUE(ieee_equal_complex_float(b[0], csetf(1.0F, 1.0F), 1.0e-5F), "left x0");
        ASSERT_TRUE(ieee_equal_complex_float(b[1], csetf(2.0F, -1.0F), 1.0e-5F), "left x1");

        side = 'R';
        uplo = 'U';
        m = 1;
        n = 2;
        float _Complex a_right[4] = {csetf(1.0F, 1.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(2.0F, -1.0F)};
        int lda_right = 2;
        int ldb_right = 1;
        float _Complex b_right[2] = {csetf(1.0F, 3.0F), csetf(0.0F, -5.0F)};

        ctrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a_right, &lda_right, b_right, &ldb_right, &info);

        ASSERT_EQ_INT(info, 0, "right solve info");
        ASSERT_TRUE(ieee_equal_complex_float(b_right[0], csetf(2.0F, 1.0F), 1.0e-5F), "right x0");
        ASSERT_TRUE(ieee_equal_complex_float(b_right[1], csetf(1.0F, -2.0F), 1.0e-5F), "right x1");
    }

    TEST_CASE("supports conjugate transpose, alpha zero, and singular diagonals");
    {
        char side = 'L';
        char uplo = 'U';
        char transa = 'C';
        char diag = 'N';
        int m = 2;
        int n = 1;
        float _Complex alpha = csetf(1.0F, 0.0F);
        float _Complex a[4] = {csetf(1.0F, 1.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(2.0F, -1.0F)};
        int lda = 2;
        float _Complex b[2] = {csetf(0.0F, -2.0F), csetf(3.0F, 4.0F)};
        int ldb = 2;
        int info = -1;

        ctrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "conjugate transpose info");
        ASSERT_TRUE(ieee_equal_complex_float(b[0], csetf(1.0F, -1.0F), 1.0e-5F), "conjugate x0");
        ASSERT_TRUE(ieee_equal_complex_float(b[1], csetf(2.0F, 1.0F), 1.0e-5F), "conjugate x1");

        alpha = csetf(0.0F, 0.0F);
        float _Complex b_zero[4] = {csetf(1.0F, 1.0F), csetf(2.0F, -1.0F), csetf(3.0F, 0.0F), csetf(-2.0F, 4.0F)};
        m = 2;
        n = 2;
        ldb = 2;
        ctrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b_zero, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "alpha zero info");
        ASSERT_TRUE(ieee_equal_complex_float(b_zero[0], csetf(0.0F, 0.0F), 0.0F), "alpha zero b0");
        ASSERT_TRUE(ieee_equal_complex_float(b_zero[1], csetf(0.0F, 0.0F), 0.0F), "alpha zero b1");
        ASSERT_TRUE(ieee_equal_complex_float(b_zero[2], csetf(0.0F, 0.0F), 0.0F), "alpha zero b2");
        ASSERT_TRUE(ieee_equal_complex_float(b_zero[3], csetf(0.0F, 0.0F), 0.0F), "alpha zero b3");

        alpha = csetf(1.0F, 0.0F);
        side = 'L';
        uplo = 'L';
        transa = 'N';
        float _Complex a_sing[4] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
        float _Complex b_sing[2] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F)};
        m = 2;
        n = 1;
        ldb = 2;
        ctrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a_sing, &lda, b_sing, &ldb, &info);
        ASSERT_EQ_INT(info, 2, "singular diagonal info");
    }
}

int main(void) {
    test_ctrsm_ex_basic();
    print_test_summary("ctrsm_ex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
