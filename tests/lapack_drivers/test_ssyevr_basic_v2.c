/* Additional dedicated tests for ssyevr_. */
#include "../test_common.h"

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

static void assert_padding_preserved(const float *z, int n, int ldz, int columns, float pad, const char *label) {
    for (int col = 0; col < columns; col++) {
        for (int row = n; row < ldz; row++) {
            char message[128];

            snprintf(message, sizeof(message), "%s padding row %d col %d preserved", label, row, col);
            ASSERT_EQ_FLT(z[row + (col * ldz)], pad, 1.0E-6F, message);
        }
    }
}

static void test_ssyevr_basic_v2(void) {
    TEST_SUITE("ssyevr_ basic v2");

    TEST_CASE("Detects empty interval subset beyond the spectrum");
    {
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        float a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        int lda = 3;
        float vl = 5.25F;
        float vu = 6.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = -1;
        float w[3] = {0.0F, 0.0F, 0.0F};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevr empty interval subset info");
        ASSERT_EQ_INT(m, 0, "ssyevr empty interval subset count");
    }

    TEST_CASE("Non-unit padded dense layout returns indexed subset eigenvectors and support");
    {
        char jobz = 'V';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        const float original_a[9] = {2.0F, 1.0F, 0.0F, 1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 5.0F};
        float a[15] = {
            2.0F, 1.0F, 0.0F, -91.0F, -91.0F,
            1.0F, 2.0F, 0.0F, -91.0F, -91.0F,
            0.0F, 0.0F, 5.0F, -91.0F, -91.0F,
        };
        int lda = 5;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 2;
        int iu = 3;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F, 0.0F, 0.0F};
        float z[10];
        const float pad = -77.0F;
        int ldz = 5;
        int isuppz[6] = {0, 0, 0, 0, 0, 0};
        float work[78] = {0.0F};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        ssyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ssyevr non-unit indexed info");
        ASSERT_EQ_INT(m, 2, "ssyevr non-unit indexed count");
        ASSERT_EQ_FLT(w[0], 3.0F, 2.0E-4F, "ssyevr non-unit indexed eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 2.0E-4F, "ssyevr non-unit indexed eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "ssyevr non-unit indexed support 0 start");
        ASSERT_EQ_INT(isuppz[1], 3, "ssyevr non-unit indexed support 0 end");
        ASSERT_EQ_INT(isuppz[2], 1, "ssyevr non-unit indexed support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "ssyevr non-unit indexed support 1 end");
        assert_column_normalized(z, n, ldz, 0, "ssyevr non-unit indexed");
        assert_column_normalized(z, n, ldz, 1, "ssyevr non-unit indexed");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "ssyevr non-unit indexed");
        assert_symmetric_residual(original_a, n, 3, z, ldz, 0, w[0], "ssyevr non-unit indexed");
        assert_symmetric_residual(original_a, n, 3, z, ldz, 1, w[1], "ssyevr non-unit indexed");
        assert_padding_preserved(z, n, ldz, m, pad, "ssyevr non-unit indexed");
    }
}

int main(void) {
    srand(42);
    test_ssyevr_basic_v2();
    print_test_summary("ssyevr_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
