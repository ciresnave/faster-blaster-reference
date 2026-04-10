/* Test for sorgtr_ */
#include "../test_common.h"

extern void sorgtr_(char *uplo, int *n, float *a, int *lda, const float *tau, float *work, int *lwork, int *info);

static void assert_identity_matrix(const float *a, int lda, int n, const char *label) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            const float expected = (row == col) ? 1.0F : 0.0F;
            ASSERT_EQ_FLT(a[row + (col * lda)], expected, 1.0e-6F, label);
        }
    }
}

static void test_sorgtr_basic(void) {
    TEST_SUITE("sorgtr_ basic");

    TEST_CASE("rejects invalid uplo");
    {
        char uplo = 'X';
        int n = 3;
        float a[9] = {0.0F};
        int lda = 3;
        float tau[2] = {0.0F, 0.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int lwork = 3;
        int info = 0;
        sorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "sorgtr_: invalid uplo");
    }

    TEST_CASE("rejects negative n");
    {
        char uplo = 'U';
        int n = -1;
        float a[1] = {0.0F};
        int lda = 1;
        float tau[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int info = 0;
        sorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "sorgtr_: negative n");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char uplo = 'U';
        int n = 4;
        float a[16] = {0.0F};
        int lda = 4;
        float tau[3] = {0.0F, 0.0F, 0.0F};
        float work[1] = {0.0F};
        int lwork = -1;
        int info = 0;
        sorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "sorgtr_: workspace query info");
        ASSERT_TRUE(work[0] >= 1.0F, "sorgtr_: workspace query positive");
    }

    TEST_CASE("upper zero tau yields identity");
    {
        char uplo = 'U';
        int n = 4;
        float a[16];
        for (int i = 0; i < 16; ++i) {
            a[i] = (float)(i + 1);
        }
        int lda = 4;
        float tau[3] = {0.0F, 0.0F, 0.0F};
        float work[8] = {0.0F};
        int lwork = 8;
        int info = 0;
        sorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "sorgtr_: upper info");
        assert_identity_matrix(a, lda, n, "sorgtr_: upper identity");
    }

    TEST_CASE("lower zero tau yields identity");
    {
        char uplo = 'L';
        int n = 4;
        float a[16];
        for (int i = 0; i < 16; ++i) {
            a[i] = (float)(100 + i);
        }
        int lda = 4;
        float tau[3] = {0.0F, 0.0F, 0.0F};
        float work[8] = {0.0F};
        int lwork = 8;
        int info = 0;
        sorgtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "sorgtr_: lower info");
        assert_identity_matrix(a, lda, n, "sorgtr_: lower identity");
    }
}

int main(void) {
    srand(42);
    test_sorgtr_basic();
    print_test_summary("sorgtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
