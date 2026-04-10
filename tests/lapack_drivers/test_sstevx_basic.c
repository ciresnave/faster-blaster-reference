/* Tests for sstevx_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void sstevx_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *info);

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

static void test_sstevx_basic(void) {
    TEST_SUITE("sstevx_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char range = 'A';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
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
        int iwork[1] = {0};
        int info = 0;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork, &info);
        ASSERT_EQ_INT(info, -1, "sstevx rejects invalid jobz");
    }

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[2] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, iwork, &info);
        ASSERT_EQ_INT(info, -2, "sstevx rejects invalid range");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char jobz = 'N';
        char range = 'A';
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[1] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, iwork, &info);
        ASSERT_EQ_INT(info, -3, "sstevx rejects negative n");
    }

    TEST_CASE("Invalid index range returns argument error");
    {
        char jobz = 'N';
        char range = 'I';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 2;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = 0;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, iwork, &info);
        ASSERT_EQ_INT(info, -8, "sstevx validates il");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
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
        int iwork[1] = {0};
        int info = 0;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork, &info);
        ASSERT_EQ_INT(info, -14, "sstevx validates ldz");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char jobz = 'N';
        char range = 'A';
        int n = 0;
        float d[1] = {123.0F};
        float e[1] = {456.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = -1;
        float w[1] = {0.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};
        int info = -9;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sstevx n=0 info");
        ASSERT_EQ_INT(m, 0, "sstevx n=0 m");
    }

    TEST_CASE("Range A with vectors returns full orthonormal spectrum");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[54] = {0.0F};
        int iwork[30] = {0};
        int info = 0;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sstevx full spectrum info");
        ASSERT_EQ_INT(m, 3, "sstevx full spectrum count");
        ASSERT_EQ_FLT(w[0], 1.0F, 1.0E-4F, "sstevx full spectrum eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 1.0E-4F, "sstevx full spectrum eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 1.0E-4F, "sstevx full spectrum eigenvalue 2");
        assert_column_normalized(z, n, ldz, 0, "sstevx full spectrum");
        assert_column_normalized(z, n, ldz, 1, "sstevx full spectrum");
        assert_column_normalized(z, n, ldz, 2, "sstevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "sstevx full spectrum");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "sstevx full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "sstevx full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "sstevx full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "sstevx full spectrum");
    }

    TEST_CASE("Range V without vectors returns subset");
    {
        char jobz = 'N';
        char range = 'V';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float vl = 1.5F;
        float vu = 4.5F;
        int il = 0;
        int iu = 0;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float work[54] = {0.0F};
        int iwork[30] = {0};
        int info = 0;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sstevx interval subset info");
        ASSERT_EQ_INT(m, 1, "sstevx interval subset count");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-4F, "sstevx interval subset eigenvalue");
    }

    TEST_CASE("Range I with vectors returns indexed subset");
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
        int il = 1;
        int iu = 2;
        float abstol = 0.0F;
        int m = 0;
        float w[3] = {0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[54] = {0.0F};
        int iwork[30] = {0};
        int info = 0;

        sstevx_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "sstevx index subset info");
        ASSERT_EQ_INT(m, 2, "sstevx index subset count");
        ASSERT_EQ_FLT(w[0], 1.0F, 1.0E-4F, "sstevx index subset eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 1.0E-4F, "sstevx index subset eigenvalue 1");
        assert_column_normalized(z, n, ldz, 0, "sstevx index subset");
        assert_column_normalized(z, n, ldz, 1, "sstevx index subset");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstevx index subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "sstevx index subset");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "sstevx index subset");
    }
}

int main(void) {
    srand(42);
    test_sstevx_basic();
    print_test_summary("sstevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
