/* Tests for zhpevd_ */
#include "../test_common.h"

#include <math.h>

extern void zhpevd_(char *jobz, char *uplo, int *n, double _Complex *ap, double *w, double _Complex *z, int *ldz,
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

static void test_zhpevd_basic(void) {
    TEST_SUITE("zhpevd_ basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {0};
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[34] = {0.0};
        int lrwork = 34;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        zhpevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "zhpevd rejects invalid jobz");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {0};
        double w[3] = {0.0};
        double _Complex z[3] = {0};
        int ldz = 1;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[32] = {0.0};
        int lrwork = 32;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        zhpevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -7, "zhpevd validates ldz");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {0};
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[1] = {0.0};
        int lrwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        zhpevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhpevd workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 15.0, 1.0E-12, "zhpevd workspace query lwork");
        ASSERT_EQ_DBL(rwork[0], 34.0, 1.0E-12, "zhpevd workspace query lrwork");
        ASSERT_EQ_INT(iwork[0], 18, "zhpevd workspace query liwork");
    }

    TEST_CASE("Upper packed input returns eigenvalues");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {make_cd(2.0, 0.0), make_cd(0.0, -1.0), make_cd(2.0, 0.0),
                                 make_cd(0.0, 0.0), make_cd(0.0, 0.0),  make_cd(5.0, 0.0)};
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[16] = {0.0};
        int lrwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        zhpevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhpevd upper packed info");
        ASSERT_EQ_DBL(w[0], 1.0, 3.0E-10, "zhpevd upper packed eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 3.0E-10, "zhpevd upper packed eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 3.0E-10, "zhpevd upper packed eigenvalue 2");
    }

    TEST_CASE("Lower packed input returns normalized eigenvectors");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        const double _Complex original_a[9] = {make_cd(2.0, 0.0),  make_cd(0.0, 1.0), make_cd(0.0, 0.0),
                                               make_cd(0.0, -1.0), make_cd(2.0, 0.0), make_cd(0.0, 0.0),
                                               make_cd(0.0, 0.0),  make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        double _Complex ap[6] = {make_cd(2.0, 0.0), make_cd(0.0, 1.0), make_cd(0.0, 0.0),
                                 make_cd(2.0, 0.0), make_cd(0.0, 0.0), make_cd(5.0, 0.0)};
        double w[3] = {0.0};
        double _Complex z[9] = {0};
        int ldz = 3;
        double _Complex work[16] = {0};
        int lwork = 16;
        double rwork[34] = {0.0};
        int lrwork = 34;
        int iwork[18] = {0};
        int liwork = 18;
        int info = 0;

        zhpevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, rwork, &lrwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "zhpevd lower packed info");
        ASSERT_EQ_DBL(w[0], 1.0, 3.0E-10, "zhpevd lower packed eigenvalue 0");
        ASSERT_EQ_DBL(w[1], 3.0, 3.0E-10, "zhpevd lower packed eigenvalue 1");
        ASSERT_EQ_DBL(w[2], 5.0, 3.0E-10, "zhpevd lower packed eigenvalue 2");
        assert_column_normalized(z, n, ldz, 0, "zhpevd lower packed");
        assert_column_normalized(z, n, ldz, 1, "zhpevd lower packed");
        assert_column_normalized(z, n, ldz, 2, "zhpevd lower packed");
        assert_hermitian_residual(original_a, n, ldz, z, 0, w[0], "zhpevd lower packed");
        assert_hermitian_residual(original_a, n, ldz, z, 1, w[1], "zhpevd lower packed");
        assert_hermitian_residual(original_a, n, ldz, z, 2, w[2], "zhpevd lower packed");
    }
}

int main(void) {
    srand(42);
    test_zhpevd_basic();
    print_test_summary("zhpevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
