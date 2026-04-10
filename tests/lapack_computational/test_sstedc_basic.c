/* Tests for sstedc_ */
#include "../test_common.h"

#include <stdio.h>

extern void sstedc_(const char *compz, const int *n, float *d, float *e, float *z, const int *ldz, float *work,
                    const int *lwork, int *iwork, const int *liwork, int *info);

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
        ASSERT_EQ_FLT(accum, eigenvalue * z[row + (column * ldz)], 1.0E-4F, message);
    }
}

static void test_sstedc_basic(void) {
    TEST_SUITE("sstedc_ basic");

    TEST_CASE("Invalid compz returns argument error");
    {
        char compz = 'X';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[4] = {0.0F};
        int ldz = 2;
        float work[24] = {0.0F};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "sstedc rejects invalid compz");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char compz = 'N';
        int n = -1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "sstedc rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char compz = 'I';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[2] = {0.0F};
        int ldz = 1;
        float work[24] = {0.0F};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -6, "sstedc validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char compz = 'I';
        int n = 3;
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[1] = {0.0F};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstedc workspace query info");
        ASSERT_EQ_FLT(work[0], 54.0F, 1.0E-5F, "sstedc workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 24, "sstedc workspace query liwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char compz = 'N';
        int n = 0;
        float d[1] = {123.0F};
        float e[1] = {456.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[1] = {0.0F};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -9;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstedc n=0 info");
    }

    TEST_CASE("Compz N returns sorted eigenvalues");
    {
        char compz = 'N';
        int n = 2;
        float d[2] = {2.0F, 2.0F};
        float e[1] = {1.0F};
        float z[1] = {0.0F};
        int ldz = 1;
        float work[24] = {0.0F};
        int lwork = 24;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstedc eigenvalue-only info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-4F, "sstedc eigenvalue-only eigenvalue 0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-4F, "sstedc eigenvalue-only eigenvalue 1");
    }

    TEST_CASE("Compz I returns full orthonormal eigenbasis");
    {
        char compz = 'I';
        int n = 3;
        const float diag[3] = {2.0F, 2.0F, 5.0F};
        const float offdiag[2] = {1.0F, 0.0F};
        float d[3] = {2.0F, 2.0F, 5.0F};
        float e[2] = {1.0F, 0.0F};
        float z[9] = {0.0F};
        int ldz = 3;
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[24] = {0};
        int liwork = 24;
        int info = 0;

        sstedc_(&compz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstedc eigenvectors info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-4F, "sstedc eigenvectors eigenvalue 0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-4F, "sstedc eigenvectors eigenvalue 1");
        ASSERT_EQ_FLT(d[2], 5.0F, 1.0E-4F, "sstedc eigenvectors eigenvalue 2");
        assert_column_normalized(z, n, ldz, 0, "sstedc eigenvectors");
        assert_column_normalized(z, n, ldz, 1, "sstedc eigenvectors");
        assert_column_normalized(z, n, ldz, 2, "sstedc eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstedc eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "sstedc eigenvectors");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "sstedc eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, d[0], "sstedc eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, d[1], "sstedc eigenvectors");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, d[2], "sstedc eigenvectors");
    }
}

int main(void) {
    srand(42);
    test_sstedc_basic();
    print_test_summary("sstedc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
