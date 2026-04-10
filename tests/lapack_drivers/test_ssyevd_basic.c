/* Tests for ssyevd_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void ssyevd_(const char *jobz, const char *uplo, const int *n, float *a, const int *lda, float *w, float *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);

static void assert_column_normalized(const float *a, int n, int lda, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        const float value = a[row + (column * lda)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 2.0E-4F, message);
}

static void assert_columns_orthogonal(const float *a, int n, int lda, int left_col, int right_col, const char *label) {
    float dot = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        dot += a[row + (left_col * lda)] * a[row + (right_col * lda)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    ASSERT_EQ_FLT(dot, 0.0F, 2.0E-4F, message);
}

static void assert_symmetric_residual(const float *original_a, int n, int lda, const float *vectors, int column,
                                      float eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        float accum = 0.0F;
        char message[128];

        for (int col = 0; col < n; col++) {
            accum += original_a[row + (col * lda)] * vectors[col + (column * lda)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_FLT(accum, eigenvalue * vectors[row + (column * lda)], 3.0E-4F, message);
    }
}

static void test_ssyevd_basic(void) {
    TEST_SUITE("ssyevd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 2;
        float w[2] = {0.0F};
        float work[52] = {0.0F};
        int lwork = 52;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "ssyevd rejects invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        char jobz = 'N';
        char uplo = 'X';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 2;
        float w[2] = {0.0F};
        float work[52] = {0.0F};
        int lwork = 52;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "ssyevd rejects invalid uplo");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 1;
        float w[2] = {0.0F};
        float work[52] = {0.0F};
        int lwork = 52;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -5, "ssyevd validates lda");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 2;
        float w[2] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -8, "ssyevd validates lwork");
    }

    TEST_CASE("Insufficient liwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 2;
        float w[2] = {0.0F};
        float work[52] = {0.0F};
        int lwork = 52;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -10, "ssyevd validates liwork");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float w[3] = {0.0F};
        float work[1] = {0.0F};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevd workspace query info");
        ASSERT_EQ_FLT(work[0], 78.0F, 1.0E-5F, "ssyevd workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 30, "ssyevd workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        float a[1] = {123.0F};
        int lda = 1;
        float w[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevd n=0 info");
    }

    TEST_CASE("Jobz N returns sorted eigenvalues");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float w[3] = {0.0F};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevd eigenvalues info");
        ASSERT_EQ_FLT(w[0], 1.0F, 2.0E-4F, "ssyevd eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 2.0E-4F, "ssyevd eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 2.0E-4F, "ssyevd eigenvalue 2");
    }

    TEST_CASE("Jobz V returns orthonormal eigenvectors from lower triangle input");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        const float original_a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float a[9] = {2.0F, 1.0F, 0.0F, 99.0F, 2.0F, 0.0F, -7.0F, 13.0F, 5.0F};
        int lda = 3;
        float w[3] = {0.0F};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        ssyevd_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevd vectors info");
        ASSERT_EQ_FLT(w[0], 1.0F, 2.0E-4F, "ssyevd vectors eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 2.0E-4F, "ssyevd vectors eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 2.0E-4F, "ssyevd vectors eigenvalue 2");
        assert_column_normalized(a, n, lda, 0, "ssyevd vectors");
        assert_column_normalized(a, n, lda, 1, "ssyevd vectors");
        assert_column_normalized(a, n, lda, 2, "ssyevd vectors");
        assert_columns_orthogonal(a, n, lda, 0, 1, "ssyevd vectors");
        assert_columns_orthogonal(a, n, lda, 0, 2, "ssyevd vectors");
        assert_columns_orthogonal(a, n, lda, 1, 2, "ssyevd vectors");
        assert_symmetric_residual(original_a, n, lda, a, 0, w[0], "ssyevd vectors");
        assert_symmetric_residual(original_a, n, lda, a, 1, w[1], "ssyevd vectors");
        assert_symmetric_residual(original_a, n, lda, a, 2, w[2], "ssyevd vectors");
    }
}

int main(void) {
    srand(42);
    test_ssyevd_basic();
    print_test_summary("ssyevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
