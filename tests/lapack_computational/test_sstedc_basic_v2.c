/* Additional dedicated tests for sstedc_. */
#include "../test_common.h"
#include <blas_reference.h>

#include <stdio.h>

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

static void assert_rows_zero(const float *z, int ldz, int column, int row_begin, int row_end, const char *label) {
    for (int row = row_begin; row < row_end; row++) {
        char message[128];

        snprintf(message, sizeof(message), "%s column %d row %d outside block", label, column, row);
        ASSERT_EQ_FLT(z[row + (column * ldz)], 0.0F, 1.0E-5F, message);
    }
}

static void assert_padding_preserved(const float *z, int n, int ldz, float pad, const char *label) {
    for (int col = 0; col < n; col++) {
        for (int row = n; row < ldz; row++) {
            char message[128];

            snprintf(message, sizeof(message), "%s padding row %d col %d preserved", label, row, col);
            ASSERT_EQ_FLT(z[row + (col * ldz)], pad, 1.0E-6F, message);
        }
    }
}

static void test_sstedc_basic_v2(void) {
    TEST_SUITE("sstedc_ basic v2");

    TEST_CASE("Detects too-small eigenvector workspace for split-block solve");
    {
        char compz = 'I';
        int n = 4;
        float d[4] = {2.0F, 2.0F, 5.0F, 5.0F};
        float e[3] = {1.0F, 0.0F, 1.0F};
        float z[24] = {0.0F};
        int ldz = 6;
        float work[5] = {0.0F};
        int lwork = 5;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -8, "sstedc detects too-small eigenvector workspace");
    }

    TEST_CASE("Non-unit padded layout preserves split-block subset eigenvectors");
    {
        char compz = 'I';
        int n = 4;
        const float diag[4] = {2.0F, 2.0F, 5.0F, 5.0F};
        const float offdiag[3] = {1.0F, 0.0F, 1.0F};
        float d[4] = {2.0F, 2.0F, 5.0F, 5.0F};
        float e[3] = {1.0F, 0.0F, 1.0F};
        float z[24];
        const float pad = -77.0F;
        int ldz = 6;
        float work[6] = {0.0F};
        int lwork = 6;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        for (int idx = 0; idx < 24; idx++) {
            z[idx] = pad;
        }

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstedc non-unit subset info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-4F, "sstedc non-unit subset eigenvalue 0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-4F, "sstedc non-unit subset eigenvalue 1");
        ASSERT_EQ_FLT(d[2], 4.0F, 1.0E-4F, "sstedc non-unit subset eigenvalue 2");
        ASSERT_EQ_FLT(d[3], 6.0F, 1.0E-4F, "sstedc non-unit subset eigenvalue 3");
        assert_column_normalized(z, n, ldz, 0, "sstedc non-unit subset");
        assert_column_normalized(z, n, ldz, 1, "sstedc non-unit subset");
        assert_column_normalized(z, n, ldz, 2, "sstedc non-unit subset");
        assert_column_normalized(z, n, ldz, 3, "sstedc non-unit subset");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstedc non-unit subset");
        assert_columns_orthogonal(z, n, ldz, 2, 3, "sstedc non-unit subset");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "sstedc non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, d[0], "sstedc non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, d[1], "sstedc non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, d[2], "sstedc non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 3, d[3], "sstedc non-unit subset");
        assert_rows_zero(z, ldz, 0, 2, 4, "sstedc non-unit subset");
        assert_rows_zero(z, ldz, 1, 2, 4, "sstedc non-unit subset");
        assert_rows_zero(z, ldz, 2, 0, 2, "sstedc non-unit subset");
        assert_rows_zero(z, ldz, 3, 0, 2, "sstedc non-unit subset");
        assert_padding_preserved(z, n, ldz, pad, "sstedc non-unit subset");
    }
}

int main(void) {
    srand(42);
    test_sstedc_basic_v2();
    print_test_summary("sstedc_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}