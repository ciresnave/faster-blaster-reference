#include "../test_common.h"

// NOLINTNEXTLINE(readability-identifier-naming)
extern void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static float complex_abs_sq_f(float _Complex value) {
    const float real_part = __real__ value;
    const float imag_part = __imag__ value;
    return (real_part * real_part) + (imag_part * imag_part);
}

static void assert_type1_vector_solution(float _Complex x, float a_value, float b_value, float eigenvalue,
                                         const char *label) {
    const float b_norm = complex_abs_sq_f(x) * b_value;
    const float residual_real = (a_value * (__real__ x)) - (eigenvalue * b_value * (__real__ x));
    const float residual_imag = (a_value * (__imag__ x)) - (eigenvalue * b_value * (__imag__ x));
    char norm_message[128];
    char residual_real_message[128];
    char residual_imag_message[128];

    snprintf(norm_message, sizeof(norm_message), "%s B-normalized", label);
    snprintf(residual_real_message, sizeof(residual_real_message), "%s residual real", label);
    snprintf(residual_imag_message, sizeof(residual_imag_message), "%s residual imag", label);
    ASSERT_EQ_FLT(b_norm, 1.0F, 2.0E-4F, norm_message);
    ASSERT_EQ_FLT(residual_real, 0.0F, 2.0E-4F, residual_real_message);
    ASSERT_EQ_FLT(residual_imag, 0.0F, 2.0E-4F, residual_imag_message);
}

static void test_csygv_basic(void) {
    TEST_SUITE("csygv_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {make_cf(6.0F, 0.0F)};
        int lda = 1;
        float _Complex b[1] = {make_cf(2.0F, 0.0F)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[2] = {0};
        int lwork = 2;
        float rwork[3] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -1, "csygv invalid itype");
    }

    TEST_CASE("Invalid jobz returns argument error");
    {
        int itype = 1;
        char jobz = 'X';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {make_cf(6.0F, 0.0F)};
        int lda = 1;
        float _Complex b[1] = {make_cf(2.0F, 0.0F)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[2] = {0};
        int lwork = 2;
        float rwork[3] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -2, "csygv invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'X';
        int n = 1;
        float _Complex a[1] = {make_cf(6.0F, 0.0F)};
        int lda = 1;
        float _Complex b[1] = {make_cf(2.0F, 0.0F)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[2] = {0};
        int lwork = 2;
        float rwork[3] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -3, "csygv invalid uplo");
    }

    TEST_CASE("Invalid lda and ldb are rejected");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(4.0F, 0.0F)};
        int lda = 1;
        float _Complex b[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldb = 2;
        float w[2] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[8] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -6, "csygv invalid lda");

        lda = 2;
        ldb = 1;
        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -8, "csygv invalid ldb");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        float _Complex a[4] = {make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(4.0F, 0.0F)};
        int lda = 2;
        float _Complex b[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldb = 2;
        float w[2] = {0.0F};
        float _Complex work[3] = {0};
        int lwork = 3;
        float rwork[8] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -11, "csygv insufficient lwork");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        float _Complex a[9] = {0};
        int lda = 3;
        float _Complex b[9] = {0};
        int ldb = 3;
        float w[3] = {0.0F};
        float _Complex work[1] = {0};
        int lwork = -1;
        float rwork[8] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "csygv workspace query info");
        ASSERT_EQ_FLT(__real__ work[0], 15.0F, 1.0E-5F, "csygv workspace query lwork");
        ASSERT_EQ_FLT(__imag__ work[0], 0.0F, 1.0E-5F, "csygv workspace query imag");
        ASSERT_EQ_FLT(rwork[0], 6.0F, 1.0E-5F, "csygv workspace query rwork");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        float _Complex a[1] = {make_cf(1.0F, 0.0F)};
        int lda = 1;
        float _Complex b[1] = {make_cf(1.0F, 0.0F)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[1] = {0};
        int lwork = 1;
        float rwork[1] = {0.0F};
        int info = -1;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "csygv n=0 info");
    }

    TEST_CASE("Non positive definite B reports failure after factorization");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'L';
        int n = 2;
        float _Complex a[4] = {make_cf(6.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(4.0F, 0.0F)};
        int lda = 2;
        float _Complex b[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, 0.0F)};
        int ldb = 2;
        float w[2] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[8] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 3, "csygv reports non positive definite B as n plus factor info");
    }

    TEST_CASE("Type 1 returns generalized eigenvalue and B-normalized eigenvector");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 1;
        float _Complex a[1] = {make_cf(6.0F, 0.0F)};
        int lda = 1;
        float _Complex b[1] = {make_cf(2.0F, 0.0F)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[4] = {0};
        int lwork = 4;
        float rwork[4] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "csygv type1 info");
        ASSERT_EQ_FLT(w[0], 3.0F, 2.0E-4F, "csygv type1 eigenvalue");
        assert_type1_vector_solution(a[0], 6.0F, 2.0F, w[0], "csygv type1 vector");
    }

    TEST_CASE("Type 2 and type 3 apply the definite transform instead of a solve");
    {
        int n = 1;
        int lda = 1;
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[4] = {0};
        int lwork = 4;
        float rwork[4] = {0.0F};
        int info = 0;
        int itype = 2;
        char jobz = 'N';
        char uplo = 'U';
        float _Complex a_type2[1] = {make_cf(6.0F, 0.0F)};
        float _Complex b_type2[1] = {make_cf(2.0F, 0.0F)};
        float _Complex a_type3[1] = {make_cf(6.0F, 0.0F)};
        float _Complex b_type3[1] = {make_cf(2.0F, 0.0F)};

        csygv_(&itype, &jobz, &uplo, &n, a_type2, &lda, b_type2, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "csygv type2 info");
        ASSERT_EQ_FLT(w[0], 12.0F, 2.0E-4F, "csygv type2 eigenvalue");

        itype = 3;
        csygv_(&itype, &jobz, &uplo, &n, a_type3, &lda, b_type3, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "csygv type3 info");
        ASSERT_EQ_FLT(w[0], 12.0F, 2.0E-4F, "csygv type3 eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_csygv_basic();
    print_test_summary("csygv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
