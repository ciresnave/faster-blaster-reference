/* Tests for sstegr_ */
#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void sstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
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

static void test_sstegr_basic(void) {
    TEST_SUITE("sstegr_ basic");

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
        int isuppz[4] = {0};
        float work[36] = {0.0F};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -1, "sstegr rejects invalid jobz");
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
        float work[36] = {0.0F};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -2, "sstegr rejects invalid range");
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
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = 0;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -3, "sstegr rejects negative n");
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
        int isuppz[4] = {0};
        float work[36] = {0.0F};
        int lwork = 36;
        int iwork[20] = {0};
        int liwork = 20;
        int info = 0;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, -14, "sstegr validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char range = 'A';
        int n = 3;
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
        int isuppz[6] = {0};
        float work[1] = {0.0F};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstegr workspace query info");
        ASSERT_EQ_FLT(work[0], 54.0F, 1.0E-5F, "sstegr workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 30, "sstegr workspace query liwork");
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
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -9;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstegr n=0 info");
        ASSERT_EQ_INT(m, 0, "sstegr n=0 m");
    }

    TEST_CASE("Range A with vectors returns full orthonormal spectrum and support");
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
        int isuppz[6] = {0};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstegr full spectrum info");
        ASSERT_EQ_INT(m, 3, "sstegr full spectrum count");
        ASSERT_EQ_FLT(w[0], 1.0F, 1.0E-4F, "sstegr full spectrum eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 3.0F, 1.0E-4F, "sstegr full spectrum eigenvalue 1");
        ASSERT_EQ_FLT(w[2], 5.0F, 1.0E-4F, "sstegr full spectrum eigenvalue 2");
        ASSERT_EQ_INT(isuppz[0], 1, "sstegr full spectrum support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "sstegr full spectrum support 0 end");
        ASSERT_EQ_INT(isuppz[2], 1, "sstegr full spectrum support 1 start");
        ASSERT_EQ_INT(isuppz[3], 2, "sstegr full spectrum support 1 end");
        ASSERT_EQ_INT(isuppz[4], 3, "sstegr full spectrum support 2 start");
        ASSERT_EQ_INT(isuppz[5], 3, "sstegr full spectrum support 2 end");
        assert_column_normalized(z, n, ldz, 0, "sstegr full spectrum");
        assert_column_normalized(z, n, ldz, 1, "sstegr full spectrum");
        assert_column_normalized(z, n, ldz, 2, "sstegr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstegr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 0, 2, "sstegr full spectrum");
        assert_columns_orthogonal(z, n, ldz, 1, 2, "sstegr full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "sstegr full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "sstegr full spectrum");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 2, w[2], "sstegr full spectrum");
        ASSERT_EQ_FLT(z[8], 1.0F, 1.0E-4F, "sstegr singleton support value");
    }

    TEST_CASE("Range V with no vectors selects eigenvalues by interval");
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
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, NULL, NULL, NULL, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstegr range V info");
        ASSERT_EQ_INT(m, 1, "sstegr range V count");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-4F, "sstegr range V eigenvalue");
    }

    TEST_CASE("Range I with vectors selects requested eigenpairs across blocks");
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
        float w[3] = {0.0F};
        float z[6] = {0.0F};
        int ldz = 3;
        int isuppz[4] = {0};
        float work[54] = {0.0F};
        int lwork = 54;
        int iwork[30] = {0};
        int liwork = 30;
        int info = 0;

        sstegr_(&jobz, &range, &n, d, e, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork, iwork,
                &liwork, &info);
        ASSERT_EQ_INT(info, 0, "sstegr range I info");
        ASSERT_EQ_INT(m, 2, "sstegr range I count");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-4F, "sstegr range I eigenvalue 0");
        ASSERT_EQ_FLT(w[1], 5.0F, 1.0E-4F, "sstegr range I eigenvalue 1");
        ASSERT_EQ_INT(isuppz[0], 1, "sstegr range I support 0 start");
        ASSERT_EQ_INT(isuppz[1], 2, "sstegr range I support 0 end");
        ASSERT_EQ_INT(isuppz[2], 3, "sstegr range I support 1 start");
        ASSERT_EQ_INT(isuppz[3], 3, "sstegr range I support 1 end");
        assert_column_normalized(z, n, ldz, 0, "sstegr range I");
        assert_column_normalized(z, n, ldz, 1, "sstegr range I");
        assert_columns_orthogonal(z, n, ldz, 0, 1, "sstegr range I");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 0, w[0], "sstegr range I");
        assert_tridiagonal_residual(diag, offdiag, n, z, ldz, 1, w[1], "sstegr range I");
        ASSERT_EQ_FLT(z[2], 0.0F, 1.0E-5F, "sstegr range I first vector zero outside block");
        ASSERT_EQ_FLT(z[5], 1.0F, 1.0E-4F, "sstegr range I singleton value");
    }
}

int main(void) {
    srand(42);
    test_sstegr_basic();
    print_test_summary("sstegr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
