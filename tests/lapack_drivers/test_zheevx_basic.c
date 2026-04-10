/* Tests for zheevx_ */
#include "../test_common.h"

#include <math.h>

extern void zheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *lda,
                    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
                    int *ldz, double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail, int *info);

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static double complex_abs_sq_d(double _Complex value) {
    return ((__real__ value) * (__real__ value)) + ((__imag__ value) * (__imag__ value));
}

static void assert_column_normalized(const double _Complex *a, int n, int lda, int column, const char *label) {
    double norm_sq = 0.0;
    char message[128];
    int row;

    for (row = 0; row < n; row++) {
        norm_sq += complex_abs_sq_d(a[row + (column * lda)]);
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    ASSERT_EQ_DBL(norm_sq, 1.0, 3.0E-10, message);
}

static void assert_hermitian_residual(const double _Complex *original_a, int n, int lda, const double _Complex *vectors,
                                      int column, double eigenvalue, const char *label) {
    int row;

    for (row = 0; row < n; row++) {
        double accum_real = 0.0;
        double accum_imag = 0.0;
        char real_message[128];
        char imag_message[128];
        int col;

        for (col = 0; col < n; col++) {
            const double _Complex matrix_value = original_a[row + (col * lda)];
            const double _Complex vector_value = vectors[col + (column * lda)];
            accum_real += ((__real__ matrix_value) * (__real__ vector_value)) -
                          ((__imag__ matrix_value) * (__imag__ vector_value));
            accum_imag += ((__real__ matrix_value) * (__imag__ vector_value)) +
                          ((__imag__ matrix_value) * (__real__ vector_value));
        }

        snprintf(real_message, sizeof(real_message), "%s residual row %d real", label, row);
        snprintf(imag_message, sizeof(imag_message), "%s residual row %d imag", label, row);
        ASSERT_EQ_DBL(accum_real, eigenvalue * (__real__ vectors[row + (column * lda)]), 4.0E-10, real_message);
        ASSERT_EQ_DBL(accum_imag, eigenvalue * (__imag__ vectors[row + (column * lda)]), 4.0E-10, imag_message);
    }
}

static void test_zheevx_basic(void) {
    TEST_SUITE("zheevx_ basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[32] = {0.0};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        zheevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, "zheevx rejects invalid range");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[3] = {0};
        int ldz = 1;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[32] = {0.0};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        zheevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, -15, "zheevx validates ldz");
    }

    TEST_CASE("Workspace query returns recommended size");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {0};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[1] = {0.0};
        int iwork[1] = {0};
        int ifail[3] = {0};
        int info = 0;

        zheevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zheevx workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 15.0, 1.0E-12, "zheevx workspace query lwork");
    }

    TEST_CASE("Range I selects requested eigenvalues");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 0.0),
                                make_cd(0.0, 1.0), make_cd(2.0, 0.0),  make_cd(0.0, 0.0),
                                make_cd(0.0, 0.0), make_cd(0.0, 0.0),  make_cd(5.0, 0.0)};
        int lda = 3;
        double vl = 0.0;
        double vu = 0.0;
        int il = 2;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[64] = {0.0};
        int iwork[32] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        zheevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zheevx range I info");
        ASSERT_EQ_INT(m, 2, "zheevx range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 3.0E-10, "zheevx range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 3.0E-10, "zheevx range I eigenvalue 1");
    }

    TEST_CASE("Range V with vectors returns selected normalized eigenvector");
    {
        char jobz = 'V';
        char range = 'V';
        char uplo = 'L';
        int n = 3;
        const double _Complex original_a[9] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(0.0, 0.0),
                                               make_cd(0.0, 1.0), make_cd(2.0, 0.0),  make_cd(0.0, 0.0),
                                               make_cd(0.0, 0.0), make_cd(0.0, 0.0),  make_cd(5.0, 0.0)};
        double _Complex a[9] = {make_cd(2.0, 0.0),  make_cd(0.0, -1.0), make_cd(0.0, 0.0),
                                make_cd(8.0, -3.0), make_cd(2.0, 0.0),  make_cd(0.0, 0.0),
                                make_cd(-4.0, 1.0), make_cd(9.0, -2.0), make_cd(5.0, 0.0)};
        int lda = 3;
        double vl = 2.5;
        double vu = 3.5;
        int il = 1;
        int iu = 3;
        double abstol = 0.0;
        int m = 0;
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[64] = {0.0};
        int iwork[32] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        zheevx_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, &lwork, rwork,
                iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zheevx range V info");
        ASSERT_EQ_INT(m, 1, "zheevx range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 3.0E-10, "zheevx range V eigenvalue");
        assert_column_normalized(z, n, ldz, 0, "zheevx range V");
        assert_hermitian_residual(original_a, n, lda, z, 0, w[0], "zheevx range V");
    }
}

int main(void) {
    srand(42);
    test_zheevx_basic();
    print_test_summary("zheevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
