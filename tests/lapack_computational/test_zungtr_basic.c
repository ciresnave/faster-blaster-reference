/* Test for zungtr_ */
#include "../test_common.h"

extern void zungtr_(char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
                    int *lwork, int *info);

#define REALPARTD(c) (((double *)&(c))[0])
#define IMAGPARTD(c) (((double *)&(c))[1])

static double _Complex make_complexd(double real, double imag) {
    double _Complex value = 0.0;
    REALPARTD(value) = real;
    IMAGPARTD(value) = imag;
    return value;
}

static void assert_identity_matrix(const double _Complex *a, int lda, int n, const char *label) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            const double expected_real = (row == col) ? 1.0 : 0.0;
            ASSERT_EQ_DBL(REALPARTD(a[row + (col * lda)]), expected_real, 1.0e-12, label);
            ASSERT_EQ_DBL(IMAGPARTD(a[row + (col * lda)]), 0.0, 1.0e-12, label);
        }
    }
}

static void test_zungtr_basic(void) {
    TEST_SUITE("zungtr_ basic");

    TEST_CASE("rejects invalid uplo");
    {
        char uplo = 'X';
        int n = 3;
        double _Complex a[9] = {0.0};
        int lda = 3;
        double _Complex tau[2] = {0.0, 0.0};
        double _Complex work[3] = {0.0, 0.0, 0.0};
        int lwork = 3;
        int info = 0;
        zungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-1, info, "zungtr_: invalid uplo");
    }

    TEST_CASE("rejects negative n");
    {
        char uplo = 'U';
        int n = -1;
        double _Complex a[1] = {0.0};
        int lda = 1;
        double _Complex tau[1] = {0.0};
        double _Complex work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        zungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(-2, info, "zungtr_: negative n");
    }

    TEST_CASE("workspace query returns positive size");
    {
        char uplo = 'U';
        int n = 4;
        double _Complex a[16] = {0.0};
        int lda = 4;
        double _Complex tau[3] = {0.0, 0.0, 0.0};
        double _Complex work[1] = {0.0};
        int lwork = -1;
        int info = 0;
        zungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zungtr_: workspace query info");
        ASSERT_TRUE(REALPARTD(work[0]) >= 1.0, "zungtr_: workspace query positive");
    }

    TEST_CASE("upper zero tau yields identity");
    {
        char uplo = 'U';
        int n = 4;
        double _Complex a[16];
        for (int i = 0; i < 16; ++i) {
            a[i] = make_complexd((double)(i + 1), (double)(i + 17));
        }
        int lda = 4;
        double _Complex tau[3] = {0.0, 0.0, 0.0};
        double _Complex work[8] = {0.0};
        int lwork = 8;
        int info = 0;
        zungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zungtr_: upper info");
        assert_identity_matrix(a, lda, n, "zungtr_: upper identity");
    }

    TEST_CASE("lower zero tau yields identity");
    {
        char uplo = 'L';
        int n = 4;
        double _Complex a[16];
        for (int i = 0; i < 16; ++i) {
            a[i] = make_complexd((double)(100 + i), (double)(200 + i));
        }
        int lda = 4;
        double _Complex tau[3] = {0.0, 0.0, 0.0};
        double _Complex work[8] = {0.0};
        int lwork = 8;
        int info = 0;
        zungtr_(&uplo, &n, a, &lda, tau, work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "zungtr_: lower info");
        assert_identity_matrix(a, lda, n, "zungtr_: lower identity");
    }
}

int main(void) {
    srand(42);
    test_zungtr_basic();
    print_test_summary("zungtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef REALPARTD
#undef IMAGPARTD
