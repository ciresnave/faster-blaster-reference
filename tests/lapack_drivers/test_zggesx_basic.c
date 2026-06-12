#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef int logical;
typedef double doublereal;

typedef struct {
    doublereal r;
    doublereal i;
} dcomplex_t;

typedef logical (*zggesx_sel_t)(dcomplex_t *, dcomplex_t *);

extern void zggesx_(char *jobvsl, char *jobvsr, char *sort, zggesx_sel_t selctg, char *sense, integer *n, dcomplex_t *a,
                    integer *lda, dcomplex_t *b, integer *ldb, integer *sdim, dcomplex_t *alpha, dcomplex_t *beta,
                    dcomplex_t *vsl, integer *ldvsl, dcomplex_t *vsr, integer *ldvsr, doublereal *rconde,
                    doublereal *rcondv, dcomplex_t *work, integer *lwork, doublereal *rwork, integer *iwork,
                    integer *liwork, logical *bwork, integer *info);

static logical fb_select_positive_ratio(dcomplex_t *alpha, dcomplex_t *beta) {
    return fabs(beta->r) > 1.0E-12 && fabs(beta->i) <= 1.0E-12 && (alpha->r / beta->r) > 0.0;
}

static logical fb_select_negative_ratio(dcomplex_t *alpha, dcomplex_t *beta) {
    return fabs(beta->r) > 1.0E-12 && fabs(beta->i) <= 1.0E-12 && (alpha->r / beta->r) < 0.0;
}

static void test_zggesx_basic(void) {
    TEST_SUITE("zggesx_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'N';
        char sense = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer sdim = 0;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer lwork = -1;
        integer liwork = -1;
        integer info = -1;
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{1.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        doublereal rconde[1] = {0.0};
        doublereal rcondv[1] = {0.0};
        dcomplex_t work[2] = {{0.0, 0.0}, {0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        integer iwork[1] = {0};
        logical bwork[1] = {0};

        zggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr,
                &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zggesx_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 1.0, "zggesx_ reports workspace");
        ASSERT_EQ_DBL(work[0].i, 0.0, 1.0E-12, "zggesx_ workspace query keeps imaginary part zero");
        ASSERT_TRUE(iwork[0] >= 1, "zggesx_ reports integer workspace");
    }

    TEST_CASE("Sorting requires select callback");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'S';
        char sense = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer sdim = 0;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer lwork = 16;
        integer liwork = 3;
        integer info = -1;
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{1.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        doublereal rconde[1] = {0.0};
        doublereal rcondv[1] = {0.0};
        dcomplex_t work[16] = {{0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        integer iwork[3] = {0};
        logical bwork[1] = {0};

        zggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr,
                &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, -4, "zggesx_ rejects sorting without a select callback");
    }

    TEST_CASE("Condition estimates require sorting");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'N';
        char sense = 'B';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer sdim = 0;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer lwork = 16;
        integer liwork = 3;
        integer info = -1;
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{1.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        doublereal rconde[1] = {0.0};
        doublereal rcondv[1] = {0.0};
        dcomplex_t work[16] = {{0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        integer iwork[3] = {0};
        logical bwork[1] = {0};

        zggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr,
                &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, -5, "zggesx_ rejects condition estimates when sorting is disabled");
    }

    TEST_CASE("1x1 generalized Schur fallback with selected ratio");
    {
        char jobvsl = 'V';
        char jobvsr = 'V';
        char sort = 'S';
        char sense = 'B';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer sdim = -1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer lwork = 16;
        integer liwork = 3;
        integer info = -1;
        dcomplex_t a[1] = {{6.0, 0.0}};
        dcomplex_t b[1] = {{2.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        doublereal rconde[1] = {0.0};
        doublereal rcondv[1] = {0.0};
        dcomplex_t work[16] = {{0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        integer iwork[3] = {0};
        logical bwork[1] = {0};

        zggesx_(&jobvsl, &jobvsr, &sort, fb_select_positive_ratio, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta,
                vsl, &ldvsl, vsr, &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zggesx_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "zggesx_ counts selected eigenvalues");
        ASSERT_EQ_DBL(alpha[0].r, 6.0, 1.0E-12, "zggesx_ returns alpha real part");
        ASSERT_EQ_DBL(alpha[0].i, 0.0, 1.0E-12, "zggesx_ returns alpha imaginary part");
        ASSERT_EQ_DBL(beta[0].r, 2.0, 1.0E-12, "zggesx_ returns beta real part");
        ASSERT_EQ_DBL(beta[0].i, 0.0, 1.0E-12, "zggesx_ returns beta imaginary part");
        ASSERT_EQ_DBL(vsl[0].r, 1.0, 1.0E-12, "zggesx_ returns left Schur vector real part");
        ASSERT_EQ_DBL(vsl[0].i, 0.0, 1.0E-12, "zggesx_ returns left Schur vector imaginary part");
        ASSERT_EQ_DBL(vsr[0].r, 1.0, 1.0E-12, "zggesx_ returns right Schur vector real part");
        ASSERT_EQ_DBL(vsr[0].i, 0.0, 1.0E-12, "zggesx_ returns right Schur vector imaginary part");
        ASSERT_TRUE(rconde[0] > 0.0, "zggesx_ sets reciprocal condition estimate");
        ASSERT_TRUE(rcondv[0] > 0.0, "zggesx_ sets invariant-subspace condition estimate");
    }

    TEST_CASE("1x1 generalized Schur fallback with rejected ratio");
    {
        char jobvsl = 'V';
        char jobvsr = 'V';
        char sort = 'S';
        char sense = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer sdim = -1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer lwork = 16;
        integer liwork = 3;
        integer info = -1;
        dcomplex_t a[1] = {{-6.0, 0.0}};
        dcomplex_t b[1] = {{2.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        doublereal rconde[1] = {-1.0};
        doublereal rcondv[1] = {-1.0};
        dcomplex_t work[16] = {{0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        integer iwork[3] = {0};
        logical bwork[1] = {0};

        zggesx_(&jobvsl, &jobvsr, &sort, fb_select_negative_ratio, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta,
                vsl, &ldvsl, vsr, &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zggesx_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "zggesx_ counts rejected-case selection consistently");
        ASSERT_EQ_DBL(alpha[0].r, -6.0, 1.0E-12, "zggesx_ preserves rejected alpha real part");
        ASSERT_EQ_DBL(beta[0].r, 2.0, 1.0E-12, "zggesx_ preserves rejected beta real part");
        ASSERT_EQ_DBL(vsl[0].r, 1.0, 1.0E-12, "zggesx_ keeps left Schur vector identity real part");
        ASSERT_EQ_DBL(vsr[0].r, 1.0, 1.0E-12, "zggesx_ keeps right Schur vector identity real part");
    }
}

int main(void) {
    srand(42);
    test_zggesx_basic();
    print_test_summary("zggesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
