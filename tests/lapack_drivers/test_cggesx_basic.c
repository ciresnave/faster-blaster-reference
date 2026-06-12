#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef int logical;
typedef float real;

typedef struct {
    real r;
    real i;
} fcomplex_t;

typedef logical (*cggesx_sel_t)(fcomplex_t *, fcomplex_t *);

extern void cggesx_(char *jobvsl, char *jobvsr, char *sort, cggesx_sel_t selctg, char *sense, integer *n, fcomplex_t *a,
                    integer *lda, fcomplex_t *b, integer *ldb, integer *sdim, fcomplex_t *alpha, fcomplex_t *beta,
                    fcomplex_t *vsl, integer *ldvsl, fcomplex_t *vsr, integer *ldvsr, real *rconde, real *rcondv,
                    fcomplex_t *work, integer *lwork, real *rwork, integer *iwork, integer *liwork, logical *bwork,
                    integer *info);

static logical fb_select_positive_ratio(fcomplex_t *alpha, fcomplex_t *beta) {
    return fabsf(beta->r) > 1.0E-6F && fabsf(beta->i) <= 1.0E-6F && (alpha->r / beta->r) > 0.0F;
}

static logical fb_select_negative_ratio(fcomplex_t *alpha, fcomplex_t *beta) {
    return fabsf(beta->r) > 1.0E-6F && fabsf(beta->i) <= 1.0E-6F && (alpha->r / beta->r) < 0.0F;
}

static void test_cggesx_basic(void) {
    TEST_SUITE("cggesx_ basic");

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
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{1.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        real rconde[1] = {0.0F};
        real rcondv[1] = {0.0F};
        fcomplex_t work[2] = {{0.0F, 0.0F}, {0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        integer iwork[1] = {0};
        logical bwork[1] = {0};

        cggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr,
                &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cggesx_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 1.0F, "cggesx_ reports workspace");
        ASSERT_EQ_FLT(work[0].i, 0.0F, 1.0E-6F, "cggesx_ workspace query keeps imaginary part zero");
        ASSERT_TRUE(iwork[0] >= 1, "cggesx_ reports integer workspace");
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
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{1.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        real rconde[1] = {0.0F};
        real rcondv[1] = {0.0F};
        fcomplex_t work[16] = {{0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        integer iwork[3] = {0};
        logical bwork[1] = {0};

        cggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr,
                &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, -4, "cggesx_ rejects sorting without a select callback");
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
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{1.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        real rconde[1] = {0.0F};
        real rcondv[1] = {0.0F};
        fcomplex_t work[16] = {{0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        integer iwork[3] = {0};
        logical bwork[1] = {0};

        cggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr,
                &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, -5, "cggesx_ rejects condition estimates when sorting is disabled");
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
        fcomplex_t a[1] = {{6.0F, 0.0F}};
        fcomplex_t b[1] = {{2.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        real rconde[1] = {0.0F};
        real rcondv[1] = {0.0F};
        fcomplex_t work[16] = {{0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        integer iwork[3] = {0};
        logical bwork[1] = {0};

        cggesx_(&jobvsl, &jobvsr, &sort, fb_select_positive_ratio, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta,
                vsl, &ldvsl, vsr, &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cggesx_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "cggesx_ counts selected eigenvalues");
        ASSERT_EQ_FLT(alpha[0].r, 6.0F, 1.0E-5F, "cggesx_ returns alpha real part");
        ASSERT_EQ_FLT(alpha[0].i, 0.0F, 1.0E-5F, "cggesx_ returns alpha imaginary part");
        ASSERT_EQ_FLT(beta[0].r, 2.0F, 1.0E-5F, "cggesx_ returns beta real part");
        ASSERT_EQ_FLT(beta[0].i, 0.0F, 1.0E-5F, "cggesx_ returns beta imaginary part");
        ASSERT_EQ_FLT(vsl[0].r, 1.0F, 1.0E-5F, "cggesx_ returns left Schur vector real part");
        ASSERT_EQ_FLT(vsl[0].i, 0.0F, 1.0E-5F, "cggesx_ returns left Schur vector imaginary part");
        ASSERT_EQ_FLT(vsr[0].r, 1.0F, 1.0E-5F, "cggesx_ returns right Schur vector real part");
        ASSERT_EQ_FLT(vsr[0].i, 0.0F, 1.0E-5F, "cggesx_ returns right Schur vector imaginary part");
        ASSERT_TRUE(rconde[0] > 0.0F, "cggesx_ sets reciprocal condition estimate");
        ASSERT_TRUE(rcondv[0] > 0.0F, "cggesx_ sets invariant-subspace condition estimate");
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
        fcomplex_t a[1] = {{-6.0F, 0.0F}};
        fcomplex_t b[1] = {{2.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        real rconde[1] = {-1.0F};
        real rcondv[1] = {-1.0F};
        fcomplex_t work[16] = {{0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        integer iwork[3] = {0};
        logical bwork[1] = {0};

        cggesx_(&jobvsl, &jobvsr, &sort, fb_select_negative_ratio, &sense, &n, a, &lda, b, &ldb, &sdim, alpha, beta,
                vsl, &ldvsl, vsr, &ldvsr, rconde, rcondv, work, &lwork, rwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cggesx_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "cggesx_ counts rejected-case selection consistently");
        ASSERT_EQ_FLT(alpha[0].r, -6.0F, 1.0E-5F, "cggesx_ preserves rejected alpha real part");
        ASSERT_EQ_FLT(beta[0].r, 2.0F, 1.0E-5F, "cggesx_ preserves rejected beta real part");
        ASSERT_EQ_FLT(vsl[0].r, 1.0F, 1.0E-5F, "cggesx_ keeps left Schur vector identity real part");
        ASSERT_EQ_FLT(vsr[0].r, 1.0F, 1.0E-5F, "cggesx_ keeps right Schur vector identity real part");
    }
}

int main(void) {
    srand(42);
    test_cggesx_basic();
    print_test_summary("cggesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
