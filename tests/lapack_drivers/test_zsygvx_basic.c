#include "../test_common.h"

extern void zsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                    int *lda, double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol,
                    int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
                    int *iwork, int *ifail, int *info);

static void test_zsygvx_basic(void) {
    TEST_SUITE("zsygvx_ basic");

    TEST_CASE("Index range 1x1 returns selected eigenvalue");
    {
        int itype = 1;
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 1;
        double _Complex a[1] = {12.0 + (0.0 * _Complex_I)};
        int lda = 1;
        double _Complex b[1] = {4.0 + (0.0 * _Complex_I)};
        int ldb = 1;
        double vl = 0.0;
        double vu = 0.0;
        int il = 1;
        int iu = 1;
        double abstol = 0.0;
        int m = 0;
        double w[1] = {0.0};
        double _Complex z[1] = {0};
        int ldz = 1;
        double _Complex work[8] = {0};
        int lwork = 8;
        double rwork[4] = {0.0};
        int iwork[4] = {0};
        int ifail[1] = {0};
        int info = -1;

        zsygvx_(&itype, &jobz, &range, &uplo, &n, a, &lda, b, &ldb, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work,
                &lwork, rwork, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, "zsygvx info");
        ASSERT_EQ_INT(m, 1, "zsygvx selected count");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0E-12, "zsygvx eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_zsygvx_basic();
    print_test_summary("zsygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
