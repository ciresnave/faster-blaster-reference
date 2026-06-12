/* Additional dedicated tests for dstein_. */
#include "../test_common.h"
#include <blas_reference.h>

#include <math.h>
#include <stdio.h>

static void assert_column_normalized(const double *z, int n, int ldz, int column, const char *label) {
    double norm_sq = 0.0;
    char message[128];

    for (int row = 0; row < n; row++) {
        const double value = z[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_DBL(norm_sq, 1.0, 1.0E-12, message);
}

static void assert_columns_orthogonal(const double *z, int n, int ldz, int left_col, int right_col, const char *label) {
    double dot = 0.0;
    char message[128];

    for (int row = 0; row < n; row++) {
        dot += z[row + (left_col * ldz)] * z[row + (right_col * ldz)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    ASSERT_EQ_DBL(dot, 0.0, 1.0E-12, message);
}

static void assert_tridiagonal_residual(const double *d, const double *e, int n, const double *z, int ldz, int column,
                                        double eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        double accum = d[row] * z[row + (column * ldz)];
        char message[128];

        if (row > 0) {
            accum += e[row - 1] * z[(row - 1) + (column * ldz)];
        }
        if (row + 1 < n) {
            accum += e[row] * z[(row + 1) + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(accum, eigenvalue * z[row + (column * ldz)], 1.0E-12, message);
    }
}

static void test_dstein_basic_v2(void) {
    TEST_SUITE("dstein_ basic v2");

    TEST_CASE("Detects decreasing eigenvalue subset within a block");
    {
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        int m = 2;
        double w[2] = {3.0, 1.0};
        int iblock[2] = {1, 1};
        int isplit[2] = {2, 0};
        double z[4] = {0.0, 0.0, 0.0, 0.0};
        int ldz = 2;
        double work[10] = {0.0};
        int iwork[2] = {0, 0};
        int ifail[2] = {0, 0};
        int info = 0;

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -6, "dstein detects decreasing eigenvalue subset");
    }

    TEST_CASE("Non-unit padded layout returns index subset eigenvectors");
    {
        const int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        int m = 2;
        double w[2] = {3.0, 5.0};
        int iblock[2] = {1, 2};
        int isplit[3] = {2, 3, 0};
        double z[10];
        const double pad = -77.0;
        int ldz = 5;
        double work[15] = {0.0};
        int iwork[3] = {0, 0, 0};
        int ifail[2] = {0, 0};
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        dstein_(&n, d, e, &m, w, iblock, isplit, z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "dstein non-unit subset info");
        ASSERT_EQ_INT(ifail[0], 0, "dstein non-unit subset ifail 0");
        ASSERT_EQ_INT(ifail[1], 0, "dstein non-unit subset ifail 1");
        assert_column_normalized(z, n, ldz, 0, "dstein non-unit subset");
        assert_column_normalized(z, n, ldz, 1, "dstein non-unit subset");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dstein non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "dstein non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "dstein non-unit subset");
        ASSERT_EQ_DBL(z[2], 0.0, 1.0E-12, "dstein non-unit subset first vector zero outside first block");
        ASSERT_EQ_DBL(z[5], 0.0, 1.0E-12, "dstein non-unit subset singleton block first row zero");
        ASSERT_EQ_DBL(z[6], 0.0, 1.0E-12, "dstein non-unit subset singleton block second row zero");
        ASSERT_EQ_DBL(fabs(z[7]), 1.0, 1.0E-12, "dstein non-unit subset singleton block magnitude");
    }
}

int main(void) {
    srand(42);
    test_dstein_basic_v2();
    print_test_summary("dstein_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
