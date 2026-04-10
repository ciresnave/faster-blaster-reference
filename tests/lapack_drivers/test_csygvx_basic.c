#include "../test_common.h"

extern void csygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                    int *lda, float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol,
                    int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                    int *iwork, int *ifail, int *info);

static void test_csygvx_basic(void) {
    TEST_SUITE("csygvx_ basic");

    TEST_CASE("Index range 1x1 returns selected eigenvalue");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {12.0F + (0.0F * _Complex_I)};
        int lda = 1;
        float _Complex b[1] = {4.0F + (0.0F * _Complex_I)};
        int ldb = 1;
        float vl = 0.0F;
        float vu = 0.0F;
        int il = 1;
        int iu = 1;
        float abstol = 0.0F;
        int m = 0;
        float w[1] = {0.0F};
        float _Complex z[1] = {0};
        int ldz = 1;
        float _Complex work[8] = {0};
        int lwork = 8;
        float rwork[4] = {0.0F};
        int iwork[4] = {0};
        int ifail[1] = {0};
        int info = -1;

        csygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "csygvx info");
        ASSERT_EQ_INT(m, 1, "csygvx selected count");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0E-5F, "csygvx eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_csygvx_basic();
    print_test_summary("csygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
