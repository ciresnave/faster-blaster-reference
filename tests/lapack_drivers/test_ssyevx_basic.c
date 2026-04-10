/* Tests for ssyevx_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void ssyevx_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
                    const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m,
                    float *w, float *z, const int *ldz, float *work, const int *lwork, int *iwork, int *ifail,
                    int *info);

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

static void test_ssyevx_basic(void) {
    TEST_SUITE("ssyevx_ basic");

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
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int ifail[2] = {0};
        int info = 0;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, -1, "ssyevx rejects invalid jobz");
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
        int info = 0;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(info, -3, "ssyevx rejects invalid uplo");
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
        int info = 0;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(info, -6, "ssyevx validates lda");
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
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int ifail[2] = {0};
        int info = 0;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, -15, "ssyevx validates ldz");
    }

    TEST_CASE("Workspace query returns recommended size");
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
        float work[1] = {0.0F};
        int lwork = -1;
        int iwork[1] = {0};
        int ifail[3] = {0};
        int info = 0;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, 0, "ssyevx workspace query info");
        ASSERT_EQ_FLT(work[0], 78.0F, 1.0E-5F, "ssyevx workspace query lwork");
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
        int info = -1;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(info, 0, "ssyevx n=0 info");
        ASSERT_EQ_INT(m, 0, "ssyevx n=0 m");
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
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, 0, "ssyevx full spectrum info");
        ASSERT_EQ_INT(m, 3, "ssyevx full spectrum count");
        ASSERT_EQ_FLT(w[0], 1.0F, 2.0E-4F, "ssyevx full spectrum eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 2.0E-4F, "ssyevx full spectrum eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 2.0E-4F, "ssyevx full spectrum eigenvalue 2");
        ASSERT_EQ_INT(ifail[0], 0, "ssyevx full spectrum ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "ssyevx full spectrum ifail 1");
        ASSERT_EQ_INT(ifail[2], 0, "ssyevx full spectrum ifail 2");
        assert_column_normalized(z, n, ldz, 0, "ssyevx full spectrum");
        assert_column_normalized(z, n, ldz, 1, "ssyevx full spectrum");
        assert_column_normalized(z, n, ldz, 2, "ssyevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "ssyevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "ssyevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "ssyevx full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 0, w[0], "ssyevx full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 1, w[1], "ssyevx full spectrum");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 2, w[2], "ssyevx full spectrum");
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
        int info = 0;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, &lwork, iwork,
                NULL, &info);
        ASSERT_EQ_INT(info, 0, "ssyevx interval subset info");
        ASSERT_EQ_INT(m, 1, "ssyevx interval subset count");
        ASSERT_EQ_FLT(w[0], 3.0F, 2.0E-4F, "ssyevx interval subset eigenvalue");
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
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        ssyevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, iwork,
                ifail, &info);
        ASSERT_EQ_INT(info, 0, "ssyevx indexed info");
        ASSERT_EQ_INT(m, 2, "ssyevx indexed count");
        ASSERT_EQ_FLT(w[0], 3.0F, 2.0E-4F, "ssyevx indexed eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 2.0E-4F, "ssyevx indexed eigenvalue 1");
        ASSERT_EQ_INT(ifail[0], 0, "ssyevx indexed ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "ssyevx indexed ifail 1");
        assert_column_normalized(z, n, ldz, 0, "ssyevx indexed");
        assert_column_normalized(z, n, ldz, 1, "ssyevx indexed");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "ssyevx indexed");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 0, w[0], "ssyevx indexed");
        assert_symmetric_residual(original_a, n, lda, z, ldz, 1, w[1], "ssyevx indexed");
    }
}

int main(void) {
    srand(42);
    test_ssyevx_basic();
    print_test_summary("ssyevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
