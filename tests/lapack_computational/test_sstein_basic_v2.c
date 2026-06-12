/* Additional dedicated tests for sstein_. */
#include "../test_common.h"
#include <blas_reference.h>

#include <math.h>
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

static void test_sstein_basic_v2(void) {
    TEST_SUITE("sstein_ basic v2");

    TEST_CASE("Detects decreasing eigenvalue subset within a block");
    {
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        int m = 2;
        float w[2] = {3.0F, 1.0F};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldz = 2;
        float work[10] = {0.0F};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -6, "sstein detects decreasing eigenvalue subset");
    }

    TEST_CASE("Non-unit padded layout returns index subset eigenvectors");
    {
        const int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        int m = 2;
        float w[2] = {3.0F, 5.0F};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        float z[10];
        const float pad = -77.0F;
        int ldz = 5;
        float work[15] = {0.0F};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        sstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "sstein non-unit subset info");
        ASSERT_EQ_INT(ifail[0], 0, "sstein non-unit subset ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "sstein non-unit subset ifail 1");
        assert_column_normalized(z, n, ldz, 0, "sstein non-unit subset");
        assert_column_normalized(z, n, ldz, 1, "sstein non-unit subset");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstein non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "sstein non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "sstein non-unit subset");
        ASSERT_EQ_FLT(z[2], 0.0F, 1.0E-5F, "sstein non-unit subset first vector zero outside first block");
        ASSERT_EQ_FLT(z[5], 0.0F, 1.0E-5F, "sstein non-unit subset singleton block first row zero");
        ASSERT_EQ_FLT(z[6], 0.0F, 1.0E-5F, "sstein non-unit subset singleton block second row zero");
        ASSERT_EQ_FLT(fabsf(z[7]), 1.0F, 1.0E-5F, "sstein non-unit subset singleton block magnitude");
    }
}

int main(void) {
    srand(42);
    test_sstein_basic_v2();
    print_test_summary("sstein_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
