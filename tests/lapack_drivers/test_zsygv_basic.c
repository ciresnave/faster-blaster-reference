#include "../test_common.h"

// NOLINTNEXTLINE(readability-identifier-naming)
extern void zsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                   int *info);

static double _Complex make_zf(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static double complex_abs_sq_d(double _Complex value) {
    const double real_part = __real__ value;
    const double imag_part = __imag__ value;
    return (real_part * real_part) + (imag_part * imag_part);
}

static void assert_type1_vector_solution(double _Complex x, double a_value, double b_value, double eigenvalue,
                                         const char *label) {
    const double b_norm = complex_abs_sq_d(x) * b_value;
    const double residual_real = (a_value * (__real__ x)) - (eigenvalue * b_value * (__real__ x));
    const double residual_imag = (a_value * (__imag__ x)) - (eigenvalue * b_value * (__imag__ x));
    char norm_message[128];
    char residual_real_message[128];
    char residual_imag_message[128];

    snprintf(norm_message, sizeof(norm_message), "%s B-normalized", label);
    snprintf(residual_real_message, sizeof(residual_real_message), "%s residual real", label);
    snprintf(residual_imag_message, sizeof(residual_imag_message), "%s residual imag", label);
    ASSERT_EQ_DBL(b_norm, 1.0, 2.0E-10, norm_message);
    ASSERT_EQ_DBL(residual_real, 0.0, 2.0E-10, residual_real_message);
    ASSERT_EQ_DBL(residual_imag, 0.0, 2.0E-10, residual_imag_message);
}

static void test_zsygv_basic(void) {
    TEST_SUITE("zsygv_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {make_zf(6.0, 0.0)};
        int lda = 1;
        double _Complex b[1] = {make_zf(2.0, 0.0)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[2] = {0};
        int lwork = 2;
        double rwork[3] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -1, "zsygv invalid itype");
    }

    TEST_CASE("Invalid jobz returns argument error");
    {
        int itype = 1;
        char jobz = 'X';
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {make_zf(6.0, 0.0)};
        int lda = 1;
        double _Complex b[1] = {make_zf(2.0, 0.0)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[2] = {0};
        int lwork = 2;
        double rwork[3] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -2, "zsygv invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'X';
        int n = 1;
        double _Complex a[1] = {make_zf(6.0, 0.0)};
        int lda = 1;
        double _Complex b[1] = {make_zf(2.0, 0.0)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[2] = {0};
        int lwork = 2;
        double rwork[3] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -3, "zsygv invalid uplo");
    }

    TEST_CASE("Invalid lda and ldb are rejected");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_zf(6.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(4.0, 0.0)};
        int lda = 1;
        double _Complex b[4] = {make_zf(2.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(3.0, 0.0)};
        int ldb = 2;
        double w[2] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[8] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -6, "zsygv invalid lda");

        lda = 2;
        ldb = 1;
        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -8, "zsygv invalid ldb");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        double _Complex a[4] = {make_zf(6.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(4.0, 0.0)};
        int lda = 2;
        double _Complex b[4] = {make_zf(2.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(3.0, 0.0)};
        int ldb = 2;
        double w[2] = {0.0};
        double _Complex work[3] = {0};
        int lwork = 3;
        double rwork[8] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -11, "zsygv insufficient lwork");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        double _Complex a[9] = {0};
        int lda = 3;
        double _Complex b[9] = {0};
        int ldb = 3;
        double w[3] = {0.0};
        double _Complex work[1] = {0};
        int lwork = -1;
        double rwork[8] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zsygv workspace query info");
        ASSERT_EQ_DBL(__real__ work[0], 15.0, 1.0E-12, "zsygv workspace query lwork");
        ASSERT_EQ_DBL(__imag__ work[0], 0.0, 1.0E-12, "zsygv workspace query imag");
        ASSERT_EQ_DBL(rwork[0], 6.0, 1.0E-12, "zsygv workspace query rwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        double _Complex a[1] = {make_zf(1.0, 0.0)};
        int lda = 1;
        double _Complex b[1] = {make_zf(1.0, 0.0)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[1] = {0};
        int lwork = 1;
        double rwork[1] = {0.0};
        int info = -1;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zsygv n=0 info");
    }

    TEST_CASE("Non positive definite B reports failure after factorization");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'L';
        int n = 2;
        double _Complex a[4] = {make_zf(6.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(4.0, 0.0)};
        int lda = 2;
        double _Complex b[4] = {make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(0.0, 0.0), make_zf(3.0, 0.0)};
        int ldb = 2;
        double w[2] = {0.0};
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[8] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 3, "zsygv reports non positive definite B as n plus factor info");
    }

    TEST_CASE("Type 1 returns generalized eigenvalue and B-normalized eigenvector");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 1;
        double _Complex a[1] = {make_zf(6.0, 0.0)};
        int lda = 1;
        double _Complex b[1] = {make_zf(2.0, 0.0)};
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[4] = {0};
        int lwork = 4;
        double rwork[4] = {0.0};
        int info = 0;

        zsygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zsygv type1 info");
        ASSERT_EQ_DBL(w[0], 3.0, 2.0E-10, "zsygv type1 eigenvalue");
        assert_type1_vector_solution(a[0], 6.0, 2.0, w[0], "zsygv type1 vector");
    }

    TEST_CASE("Type 2 and type 3 apply the definite transform instead of a solve");
    {
        int n = 1;
        int lda = 1;
        int ldb = 1;
        double w[1] = {0.0};
        double _Complex work[4] = {0};
        int lwork = 4;
        double rwork[4] = {0.0};
        int info = 0;
        int itype = 2;
        char jobz = 'N';
        char uplo = 'U';
        double _Complex a_type2[1] = {make_zf(6.0, 0.0)};
        double _Complex b_type2[1] = {make_zf(2.0, 0.0)};
        double _Complex a_type3[1] = {make_zf(6.0, 0.0)};
        double _Complex b_type3[1] = {make_zf(2.0, 0.0)};

        zsygv_(&itype, &jobz, &uplo, &n, a_type2, &lda, b_type2, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zsygv type2 info");
        ASSERT_EQ_DBL(w[0], 12.0, 2.0E-10, "zsygv type2 eigenvalue");

        itype = 3;
        zsygv_(&itype, &jobz, &uplo, &n, a_type3, &lda, b_type3, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "zsygv type3 info");
        ASSERT_EQ_DBL(w[0], 12.0, 2.0E-10, "zsygv type3 eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_zsygv_basic();
    print_test_summary("zsygv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
