/* Additional dedicated tests for dsyevr_. */
#include "../test_common.h"

#include <stdio.h>

extern void dsyevr_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
                    const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m,
                    double *w, double *z, const int *ldz, int *isuppz, double *work, const int *lwork, int *iwork,
                    const int *liwork, int *info);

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

static void assert_symmetric_residual(const double *a, int n, int lda, const double *z, int ldz, int column,
                                      double eigenvalue, const char *label) {
    for (int row = 0; row < n; row++) {
        double accum = 0.0;
        char message[128];

        for (int col = 0; col < n; col++) {
            accum += a[row + (col * lda)] * z[col + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        ASSERT_EQ_DBL(accum, eigenvalue * z[row + (column * ldz)], 1.0E-12, message);
    }
}

static void assert_padding_preserved(const double *z, int n, int ldz, int columns, double pad, const char *label) {
    for (int col = 0; col < columns; col++) {
        for (int row = n; row < ldz; row++) {
            char message[128];

            snprintf(message, sizeof(message), "%s padding row %d col %d preserved", label, row, col);
            ASSERT_EQ_DBL(z[row + (col * ldz)], pad, 1.0E-12, message);
        }
    }
}

static void test_dsyevr_basic_v2(void) {
    TEST_SUITE("dsyevr_ basic v2");

    TEST_CASE("Detects empty interval subset beyond the spectrum");
    {
        char jobz = 'N';
        char range = 'V';
        char uplo = 'U';
        int n = 3;
        double a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        int lda = 3;
        double vl = 5.25;
        double vu = 6.0;
        int il = 0;
        int iu = 0;
        double abstol = 0.0;
        int m = -1;
        double w[3] = {0.0, 0.0, 0.0};
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        dsyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsyevr empty interval subset info");
        ASSERT_EQ_INT(m, 0, "dsyevr empty interval subset count");
    }

    TEST_CASE("Non-unit padded dense layout returns indexed subset eigenvectors and support");
    {
        char jobz = 'V';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        const double original_a[9] = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
        double a[15] = {
            2.0, 1.0, 0.0, -91.0, -91.0,
            1.0, 2.0, 0.0, -91.0, -91.0,
            0.0, 0.0, 5.0, -91.0, -91.0,
        };
        int lda = 5;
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
        int isuppz[6] = {0, 0, 0, 0, 0, 0};
        double work[78] = {0.0};
        int lwork = 78;
        int iwork[30] = {0};
        int liwork = 30;
        int info = -1;

        for (int idx = 0; idx < 10; idx++) {
            z[idx] = pad;
        }

        dsyevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dsyevr non-unit indexed info");
        ASSERT_EQ_INT(m, 2, "dsyevr non-unit indexed count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "dsyevr non-unit indexed eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 1.0E-12, "dsyevr non-unit indexed eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "dsyevr non-unit indexed support 0 start");
        ASSERT_EQ_INT(isuppz[1], 3, "dsyevr non-unit indexed support 0 end");
        ASSERT_EQ_INT(isuppz[2], 1, "dsyevr non-unit indexed support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "dsyevr non-unit indexed support 1 end");
        assert_column_normalized(z, n, ldz, 0, "dsyevr non-unit indexed");
        assert_column_normalized(z, n, ldz, 1, "dsyevr non-unit indexed");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "dsyevr non-unit indexed");
        assert_symmetric_residual(original_a, n, 3, z, ldz, 0, w[0], "dsyevr non-unit indexed");
        assert_symmetric_residual(original_a, n, 3, z, ldz, 1, w[1], "dsyevr non-unit indexed");
        assert_padding_preserved(z, n, ldz, m, pad, "dsyevr non-unit indexed");
    }
}

int main(void) {
    srand(42);
    test_dsyevr_basic_v2();
    print_test_summary("dsyevr_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
