/* Focused tests for ztrsm_ex_. */
#include "../test_common.h"

extern void ztrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double _Complex *alpha, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);

static void test_ztrsm_ex_basic(void) {
    TEST_SUITE("ztrsm_ex_ basic");

    TEST_CASE("solves left lower complex system and unit-diagonal lower solve");
    {
        char side = 'L';
        char uplo = 'L';
        char transa = 'N';
        char diag = 'N';
        int m = 2;
        int n = 1;
        double _Complex alpha = cset(1.0, 0.0);
        double _Complex a[4] = {cset(2.0, 0.0), cset(1.0, 1.0), cset(0.0, 0.0), cset(3.0, 0.0)};
        int lda = 2;
        double _Complex b[2] = {cset(2.0, 2.0), cset(6.0, -1.0)};
        int ldb = 2;
        int info = -1;

        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "left solve info");
        ASSERT_TRUE(ieee_equal_complex_double(b[0], cset(1.0, 1.0), 1.0e-12), "left x0");
        ASSERT_TRUE(ieee_equal_complex_double(b[1], cset(2.0, -1.0), 1.0e-12), "left x1");

        diag = 'U';
        double _Complex a_unit[4] = {cset(9.0, 0.0), cset(1.0, 1.0), cset(0.0, 0.0), cset(8.0, 0.0)};
        double _Complex b_unit[2] = {cset(2.0, -1.0), cset(6.0, 3.0)};

        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a_unit, &lda, b_unit, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "unit solve info");
        ASSERT_TRUE(ieee_equal_complex_double(b_unit[0], cset(2.0, -1.0), 1.0e-12), "unit x0");
        ASSERT_TRUE(ieee_equal_complex_double(b_unit[1], cset(3.0, 2.0), 1.0e-12), "unit x1");
    }

    TEST_CASE("supports right-side solve, conjugate transpose, and validation paths");
    {
        char side = 'R';
        char uplo = 'U';
        char transa = 'N';
        char diag = 'N';
        int m = 1;
        int n = 2;
        double _Complex alpha = cset(1.0, 0.0);
        double _Complex a[4] = {cset(1.0, 1.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(2.0, -1.0)};
        int lda = 2;
        double _Complex b[2] = {cset(1.0, 3.0), cset(0.0, -5.0)};
        int ldb = 1;
        int info = -1;

        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "right solve info");
        ASSERT_TRUE(ieee_equal_complex_double(b[0], cset(2.0, 1.0), 1.0e-12), "right x0");
        ASSERT_TRUE(ieee_equal_complex_double(b[1], cset(1.0, -2.0), 1.0e-12), "right x1");

        side = 'L';
        transa = 'C';
        m = 2;
        n = 1;
        ldb = 2;
        double _Complex b_conj[2] = {cset(0.0, -2.0), cset(3.0, 4.0)};
        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b_conj, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "conjugate transpose info");
        ASSERT_TRUE(ieee_equal_complex_double(b_conj[0], cset(1.0, -1.0), 1.0e-12), "conjugate x0");
        ASSERT_TRUE(ieee_equal_complex_double(b_conj[1], cset(2.0, 1.0), 1.0e-12), "conjugate x1");

        side = 'X';
        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b_conj, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "invalid side");

        side = 'L';
        int bad_lda = 1;
        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &bad_lda, b_conj, &ldb, &info);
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
        double _Complex alpha = cset(0.0, 0.0);
        double _Complex a[4] = {cset(1.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(1.0, 0.0)};
        int lda = 2;
        double _Complex b[4] = {cset(1.0, 1.0), cset(2.0, -1.0), cset(3.0, 0.0), cset(-2.0, 4.0)};
        int ldb = 2;
        int info = -1;

        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "alpha zero info");
        ASSERT_TRUE(ieee_equal_complex_double(b[0], cset(0.0, 0.0), 0.0), "alpha zero b0");
        ASSERT_TRUE(ieee_equal_complex_double(b[1], cset(0.0, 0.0), 0.0), "alpha zero b1");
        ASSERT_TRUE(ieee_equal_complex_double(b[2], cset(0.0, 0.0), 0.0), "alpha zero b2");
        ASSERT_TRUE(ieee_equal_complex_double(b[3], cset(0.0, 0.0), 0.0), "alpha zero b3");

        m = 0;
        n = 0;
        lda = 1;
        ldb = 1;
        info = -1;
        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");

        m = 2;
        n = 1;
        alpha = cset(1.0, 0.0);
        lda = 2;
        ldb = 2;
        double _Complex a_sing[4] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0)};
        double _Complex b_sing[2] = {cset(1.0, 0.0), cset(2.0, 0.0)};
        ztrsm_ex_(&side, &uplo, &transa, &diag, &m, &n, &alpha, a_sing, &lda, b_sing, &ldb, &info);
        ASSERT_EQ_INT(info, 2, "singular diagonal info");
    }
}

int main(void) {
    test_ztrsm_ex_basic();
    print_test_summary("ztrsm_ex_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
