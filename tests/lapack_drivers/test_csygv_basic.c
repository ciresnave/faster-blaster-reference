#include "../test_common.h"

extern void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_csygv_basic(void) {
    TEST_SUITE("csygv_ basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {make_cf(12.0F, 0.0F)};
        int lda = 1;
        float _Complex b[1] = {make_cf(4.0F, 0.0F)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[2] = {0.0F};
        int info = 0;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, -1, "csygv invalid itype");
    }

    TEST_CASE("Type 1 upper 1x1 returns expected eigenvalue");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {make_cf(12.0F, 0.0F)};
        int lda = 1;
        float _Complex b[1] = {make_cf(4.0F, 0.0F)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[2] = {0.0F};
        int info = -1;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "csygv type1 info");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-5F, "csygv type1 eigenvalue");
    }

    TEST_CASE("Type 3 lower 1x1 returns expected eigenvalue");
    {
        int itype = 3;
        char jobz = 'N';
        char uplo = 'L';
        int n = 1;
        float _Complex a[1] = {make_cf(2.0F, 0.0F)};
        int lda = 1;
        float _Complex b[1] = {make_cf(5.0F, 0.0F)};
        int ldb = 1;
        float w[1] = {0.0F};
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[2] = {0.0F};
        int info = -1;

        csygv_(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, rwork, &info);
        ASSERT_EQ_INT(info, 0, "csygv type3 info");
        ASSERT_EQ_FLT(w[0], 10.0F, 1.0E-5F, "csygv type3 eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_csygv_basic();
    print_test_summary("csygv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
