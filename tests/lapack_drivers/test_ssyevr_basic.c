/* Tests for ssyevr_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void ssyevr_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
                    const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m,
                    float *w, float *z, const int *ldz, int *isuppz, float *work, const int *lwork, int *iwork,
                    const int *liwork, int *info);

static void assert_column_normalized(const float *z, int n, int ldz, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        const float value = z[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 2.0E-4F, message);
}

static void assert_columns_orthogonal(const float *z, int n, int ldz, int left_col, int right_col, const char *label) {
    float dot = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        dot += z[row + (left_col * ldz)] * z[row + (right_col * ldz)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    ASSERT_EQ_FLT(dot, 0.0F, 2.0E-4F, message);
}

static void assert_symmetric_residual(const float *a, int n, int lda, const float *z, int ldz, int column,
                                      float eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        float accum = 0.0F;
        char message[128];

        for (int col = 0; col < n; col++) {
            accum += a[row + (col * lda)] * z[col + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_FLT(accum, eigenvalue * z[row + (column * ldz)], 3.0E-4F, message);
    }
}

static void test_ssyevr_basic(void) {
    TEST_SUITE("ssyevr_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        int isuppz[4] = {0};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "ssyevr rejects invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'X';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -3, "ssyevr rejects invalid uplo");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -6, "ssyevr validates lda");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 2;
        float a[4] = {2.0F, 1.0F, 1.0F, 2.0F};
        int lda = 2;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float z[2] = {0.0F};
        int ldz = 1;
        int isuppz[4] = {0};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -15, "ssyevr validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        int isuppz[6] = {0};
        float work[1] = {0.0F};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevr workspace query info");
        ASSERT_EQ_FLT(work[0], 78.0F, 1.0E-5F, "ssyevr workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 30, "ssyevr workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        char uplo = 'U';
        int n = 0;
        float a[1] = {123.0F};
        int lda = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = -1;
        float w[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevr n=0 info");
        ASSERT_EQ_INT(m, 0, "ssyevr n=0 m");
    }

    TEST_CASE("Range A with vectors returns full orthonormal spectrum");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        const float original_a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        int isuppz[6] = {0};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevr full spectrum info");
        ASSERT_EQ_INT(m, 3, "ssyevr full spectrum count");
        ASSERT_EQ_FLT(w[0], 1.0F, 2.0E-4F, "ssyevr full spectrum eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 2.0E-4F, "ssyevr full spectrum eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 2.0E-4F, "ssyevr full spectrum eigenvalue 2");
        assert_column_normalized(z, n, ldz, 0, "ssyevr full spectrum");
        assert_column_normalized(z, n, ldz, 1, "ssyevr full spectrum");
        assert_column_normalized(z, n, ldz, 2, "ssyevr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "ssyevr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "ssyevr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "ssyevr full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 0, w[0], "ssyevr full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 1, w[1], "ssyevr full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 2, w[2], "ssyevr full spectrum");
        ASSERT_TRUE(isuppz[0] >= 1 && isuppz[1] <= n, "ssyevr support bounds 0");
        ASSERT_TRUE(isuppz[2] >= 1 && isuppz[3] <= n, "ssyevr support bounds 1");
        ASSERT_TRUE(isuppz[4] >= 1 && isuppz[5] <= n, "ssyevr support bounds 2");
    }

    TEST_CASE("Range V without vectors returns subset");
    {
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float vl = 1.5F;
        float vu = 4.5F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevr interval subset info");
        ASSERT_EQ_INT(m, 1, "ssyevr interval subset count");
        ASSERT_EQ_FLT(w[0], 3.0F, 2.0E-4F, "ssyevr interval subset eigenvalue");
    }

    TEST_CASE("Range I with vectors returns indexed subset");
    {
        char jobz = 'V';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        const float original_a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        int isuppz[6] = {0};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevr indexed info");
        ASSERT_EQ_INT(m, 2, "ssyevr indexed count");
        ASSERT_EQ_FLT(w[0], 3.0F, 2.0E-4F, "ssyevr indexed eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 2.0E-4F, "ssyevr indexed eigenvalue 1");
        assert_column_normalized(z, n, ldz, 0, "ssyevr indexed");
        assert_column_normalized(z, n, ldz, 1, "ssyevr indexed");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "ssyevr indexed");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 0, w[0], "ssyevr indexed");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 1, w[1], "ssyevr indexed");
    }
}

int main(void) {
    srand(42);
    test_ssyevr_basic();
    print_test_summary("ssyevr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
