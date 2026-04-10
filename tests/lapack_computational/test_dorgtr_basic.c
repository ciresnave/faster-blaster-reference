/* Test for dorgtr_ */
#include "../test_common.h"

extern void dorgtr_(char *uplo, int *n, double *a, int *lda, const double *tau, double *work, int *lwork, int *info);

static void assert_identity_matrix(const double *a, int lda, int n, const char *label) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            const double expected = (row == col) ? 1.0 : 0.0;
            ASSERT_EQ_DBL(a[row + (col * lda)], expected, 1.0e-12, label);
        }
    }
}

static void test_dorgtr_basic(void) {
    TEST_SUITE("dorgtr_ basic");

    TEST_CASE("rejects invalid uplo");
    {
        char uplo = 'X';
        int n = 3;
        double a[9] = {0.0};
        int lda = 3;
        double tau[2] = {0.0, 0.0};
        double work[3] = {0.0, 0.0, 0.0};
        int lwork = 3;
        int info = 0;
        dorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "dorgtr_: invalid uplo");
    }

    TEST_CASE("rejects negative n");
    {
        char uplo = 'U';
        int n = -1;
        double a[1] = {0.0};
        int lda = 1;
        double tau[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        dorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "dorgtr_: negative n");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char uplo = 'U';
        int n = 4;
        double a[16] = {0.0};
        int lda = 4;
        double tau[3] = {0.0, 0.0, 0.0};
        double work[1] = {0.0};
        int lwork = -1;
        int info = 0;
        dorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dorgtr_: workspace query info");
        ASSERT_TRUE(work[0] >= 1.0, "dorgtr_: workspace query positive");
    }

    TEST_CASE("upper zero tau yields identity");
    {
        char uplo = 'U';
        int n = 4;
        double a[16];
        for (int i = 0; i < 16; ++i) {
            a[i] = (double)(i + 1);
        }
        int lda = 4;
        double tau[3] = {0.0, 0.0, 0.0};
        double work[8] = {0.0};
        int lwork = 8;
        int info = 0;
        dorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dorgtr_: upper info");
        assert_identity_matrix(a, lda, n, "dorgtr_: upper identity");
    }

    TEST_CASE("lower zero tau yields identity");
    {
        char uplo = 'L';
        int n = 4;
        double a[16];
        for (int i = 0; i < 16; ++i) {
            a[i] = (double)(100 + i);
        }
        int lda = 4;
        double tau[3] = {0.0, 0.0, 0.0};
        double work[8] = {0.0};
        int lwork = 8;
        int info = 0;
        dorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "dorgtr_: lower info");
        assert_identity_matrix(a, lda, n, "dorgtr_: lower identity");
    }
}

int main(void) {
    srand(42);
    test_dorgtr_basic();
    print_test_summary("dorgtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
