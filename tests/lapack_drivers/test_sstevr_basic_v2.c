/* Additional dedicated tests for sstevr_. */
#include "../test_common.h"

#include <stdio.h>

extern void sstevr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);

static void assert_column_normalized(const float *z, int n, int ldz, int column, const char *label) {
    float norm_sq = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        const float value = z[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_FLT(norm_sq, 1.0F, 1.0E-4F, message);
}

static void assert_columns_orthogonal(const float *z, int n, int ldz, int left_col, int right_col, const char *label) {
    float dot = 0.0F;
    char message[128];

    for (int row = 0; row < n; row++) {
        dot += z[row + (left_col * ldz)] * z[row + (right_col * ldz)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    ASSERT_EQ_FLT(dot, 0.0F, 1.0E-4F, message);
}

static void assert_tridiagonal_residual(const float *d, const float *e, int n, const float *z, int ldz, int column,
                                        float eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        float accum = d[row] * z[row + (column * ldz)];
        char message[128];

        if (row > 0) {
            accum += e[row - 1] * z[(row - 1) + (column * ldz)];
        }
        if (row + 1 < n) {
            accum += e[row] * z[(row + 1) + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_FLT(accum, eigenvalue * z[row + (column * ldz)], 1.5E-4F, message);
    }
}

static void test_sstevr_basic_v2(void) {
    TEST_SUITE("sstevr_ basic v2");

    TEST_CASE("Detects empty value subset beyond the spectrum");
    {
        char jobz = 'N';
        char range = 'V';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 5.25F;
        float vu = 6.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = -1;
        float w[3] = {0.0F, 0.0F, 0.0F};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        sstevr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstevr empty value subset info");
        ASSERT_EQ_INT(m, 0, "sstevr empty value subset count");
    }

    TEST_CASE("Non-unit padded layout returns index subset eigenvectors and support");
    {
        char jobz = 'V';
        char range = 'I';
        int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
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
        int isuppz[4] = {0, 0, 0, 0};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        sstevr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstevr non-unit subset info");
        ASSERT_EQ_INT(m, 2, "sstevr non-unit subset count");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-4F, "sstevr non-unit subset eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 1.0E-4F, "sstevr non-unit subset eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "sstevr non-unit subset support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "sstevr non-unit subset support 0 end");
        ASSERT_EQ_INT(isuppz[2], 3, "sstevr non-unit subset support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "sstevr non-unit subset support 1 end");
        assert_column_normalized(z, n, ldz, 0, "sstevr non-unit subset");
        assert_column_normalized(z, n, ldz, 1, "sstevr non-unit subset");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstevr non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "sstevr non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "sstevr non-unit subset");
    }
}

int main(void) {
    srand(42);
    test_sstevr_basic_v2();
    print_test_summary("sstevr_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}