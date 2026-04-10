/* Test for cungtr_ */
#include "../test_common.h"

extern void cungtr_(char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
                    int *lwork, int *info);

#define REALPARTF(c) (((float *)&(c))[0])
#define IMAGPARTF(c) (((float *)&(c))[1])

static float _Complex make_complexf(float real, float imag) {
    float _Complex value = 0.0F;
    REALPARTF(value) = real;
    IMAGPARTF(value) = imag;
    return value;
}

static void assert_identity_matrix(const float _Complex *a, int lda, int n, const char *label) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            const float expected_real = (row == col) ? 1.0F : 0.0F;
            ASSERT_EQ_FLT(REALPARTF(a[row + (col * lda)]), expected_real, 1.0e-6F, label);
            ASSERT_EQ_FLT(IMAGPARTF(a[row + (col * lda)]), 0.0F, 1.0e-6F, label);
        }
    }
}

static void test_cungtr_basic(void) {
    TEST_SUITE("cungtr_ basic");

    TEST_CASE("rejects invalid uplo");
    {
        char uplo = 'X';
        int n = 3;
        float _Complex a[9] = {0.0F};
        int lda = 3;
        float _Complex tau[2] = {0.0F, 0.0F};
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};
        int lwork = 3;
        int info = 0;
        cungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "cungtr_: invalid uplo");
    }

    TEST_CASE("rejects negative n");
    {
        char uplo = 'U';
        int n = -1;
        float _Complex a[1] = {0.0F};
        int lda = 1;
        float _Complex tau[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        int lwork = 1;
        int info = 0;
        cungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "cungtr_: negative n");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char uplo = 'U';
        int n = 4;
        float _Complex a[16] = {0.0F};
        int lda = 4;
        float _Complex tau[3] = {0.0F, 0.0F, 0.0F};
        float _Complex work[1] = {0.0F};
        int lwork = -1;
        int info = 0;
        cungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "cungtr_: workspace query info");
        ASSERT_TRUE(REALPARTF(work[0]) >= 1.0F, "cungtr_: workspace query positive");
    }

    TEST_CASE("upper zero tau yields identity");
    {
        char uplo = 'U';
        int n = 4;
        float _Complex a[16];
        for (int i = 0; i < 16; ++i) {
            a[i] = make_complexf((float)(i + 1), (float)(i + 17));
        }
        int lda = 4;
        float _Complex tau[3] = {0.0F, 0.0F, 0.0F};
        float _Complex work[8] = {0.0F};
        int lwork = 8;
        int info = 0;
        cungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "cungtr_: upper info");
        assert_identity_matrix(a, lda, n, "cungtr_: upper identity");
    }

    TEST_CASE("lower zero tau yields identity");
    {
        char uplo = 'L';
        int n = 4;
        float _Complex a[16];
        for (int i = 0; i < 16; ++i) {
            a[i] = make_complexf((float)(100 + i), (float)(200 + i));
        }
        int lda = 4;
        float _Complex tau[3] = {0.0F, 0.0F, 0.0F};
        float _Complex work[8] = {0.0F};
        int lwork = 8;
        int info = 0;
        cungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "cungtr_: lower info");
        assert_identity_matrix(a, lda, n, "cungtr_: lower identity");
    }
}

int main(void) {
    srand(42);
    test_cungtr_basic();
    print_test_summary("cungtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef REALPARTF
#undef IMAGPARTF
