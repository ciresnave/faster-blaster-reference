/* Additional dedicated tests for dstevr_. */
#include "../test_common.h"

#include <stdio.h>

extern void dstevr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                    int *iwork, int *liwork, int *info);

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

static void test_dstevr_basic_v2(void) {
    TEST_SUITE("dstevr_ basic v2");

    TEST_CASE("Detects empty value subset beyond the spectrum");
    {
        char jobz = 'N';
        char range = 'V';
        int n = 3;
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 5.25;
        double vu = 6.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = -1;
        double w[3] = {0.0, 0.0, 0.0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        dstevr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstevr empty value subset info");
        ASSERT_EQ_INT(m, 0, "dstevr empty value subset count");
    }

    TEST_CASE("Non-unit padded layout returns index subset eigenvectors and support");
    {
        char jobz = 'V';
        char range = 'I';
        int n = 3;
        const double diag[3] = {2.0, 2.0, 5.0};
        const double offdiag[2] = {1.0, 0.0};
        double d[3] = {2.0, 2.0, 5.0};
        double e[2] = {1.0, 0.0};
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0, 0.0, 0.0};
        double z[10];
        const double pad = -77.0;
        int ldz = 5;
        int isuppz[4] = {0, 0, 0, 0};
        double work[54] = {0.0};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        dstevr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dstevr non-unit subset info");
        ASSERT_EQ_INT(m, 2, "dstevr non-unit subset count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "dstevr non-unit subset eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 1.0E-12, "dstevr non-unit subset eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "dstevr non-unit subset support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "dstevr non-unit subset support 0 end");
        ASSERT_EQ_INT(isuppz[2], 3, "dstevr non-unit subset support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "dstevr non-unit subset support 1 end");
        assert_column_normalized(z, n, ldz, 0, "dstevr non-unit subset");
        assert_column_normalized(z, n, ldz, 1, "dstevr non-unit subset");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dstevr non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "dstevr non-unit subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "dstevr non-unit subset");
    }
}

int main(void) {
    srand(42);
    test_dstevr_basic_v2();
    print_test_summary("dstevr_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}