/* Tests for zheevr_ */
#include "../test_common.h"

#include <math.h>

extern void zheevr_(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda, double *vl, double *vu,
                    int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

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

static void test_zheevr_basic(void) {
    TEST_SUITE("zheevr_ basic");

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
        int isuppz[6] = {0};
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = 0;

        zheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -2, "zheevr rejects invalid range");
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
        int isuppz[6] = {0};
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = 0;

        zheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -15, "zheevr validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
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
        int isuppz[6] = {0};
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[1] = {0.0};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        zheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zheevr workspace query info");
        ASSERT_TRUE((__real__ work[0]) >= 1.0, "zheevr workspace query lwork");
        ASSERT_TRUE(rwork[0] >= 1.0, "zheevr workspace query lrwork");
        ASSERT_TRUE(iwork[0] >= 1, "zheevr workspace query liwork");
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
        int isuppz[6] = {0};
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = 0;

        zheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zheevr range I info");
        ASSERT_EQ_INT(m, 2, "zheevr range I count");
        ASSERT_EQ_DBL(w[0], 3.0, 3.0E-10, "zheevr range I eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 5.0, 3.0E-10, "zheevr range I eigenvalue 1");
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
        int isuppz[6] = {0};
        double _Complex work[32] = {0};
        int lwork = 32;
        double rwork[128] = {0.0};
        int lrwork = 128;
        int iwork[64] = {0};
        int liwork = 64;
        int info = 0;

        zheevr_(&jobz, &range, &uplo, &n, a, &lda, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, isuppz, work, &lwork,
                rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zheevr range V info");
        ASSERT_EQ_INT(m, 1, "zheevr range V count");
        ASSERT_EQ_DBL(w[0], 3.0, 3.0E-10, "zheevr range V eigenvalue");
        assert_column_normalized(z, n, ldz, 0, "zheevr range V");
        assert_hermitian_residual(original_a, n, lda, z, 0, w[0], "zheevr range V");
    }
}

int main(void) {
    srand(42);
    test_zheevr_basic();
    print_test_summary("zheevr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
