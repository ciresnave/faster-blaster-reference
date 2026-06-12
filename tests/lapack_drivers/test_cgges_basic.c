#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef int logical;
typedef float real;

typedef struct {
    real r;
    real i;
} fcomplex_t;

typedef logical (*cgges_sel_t)(fcomplex_t *, fcomplex_t *);

extern void cgges_(char *jobvsl, char *jobvsr, char *sort, cgges_sel_t selctg, integer *n, fcomplex_t *a, integer *lda,
                   fcomplex_t *b, integer *ldb, integer *sdim, fcomplex_t *alpha, fcomplex_t *beta, fcomplex_t *vsl,
                   integer *ldvsl, fcomplex_t *vsr, integer *ldvsr, fcomplex_t *work, integer *lwork, real *rwork,
                   logical *bwork, integer *info);

static logical fb_select_positive_ratio(fcomplex_t *alpha, fcomplex_t *beta) {
    return fabsf(beta->r) > 1.0E-6F && fabsf(beta->i) <= 1.0E-6F && (alpha->r / beta->r) > 0.0F;
}

static logical fb_select_negative_ratio(fcomplex_t *alpha, fcomplex_t *beta) {
    return fabsf(beta->r) > 1.0E-6F && fabsf(beta->i) <= 1.0E-6F && (alpha->r / beta->r) < 0.0F;
}

static void test_cgges_basic(void) {
    TEST_SUITE("cgges_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'N';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer sdim = 0;
        integer lwork = -1;
        integer info = -1;
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{1.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        fcomplex_t work[1] = {{0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        logical bwork[1] = {0};

        cgges_(&jobvsl, &jobvsr, &sort, NULL, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr, &ldvsr, work,
               &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cgges_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 1.0F, "cgges_ reports workspace");
        ASSERT_EQ_FLT(work[0].i, 0.0F, 1.0E-6F, "cgges_ workspace query keeps imaginary part zero");
    }

    TEST_CASE("Sorting requires select callback");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'S';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer sdim = 0;
        integer lwork = 8;
        integer info = -1;
        fcomplex_t a[1] = {{2.0F, 0.0F}};
        fcomplex_t b[1] = {{1.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        fcomplex_t work[8] = {{0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        logical bwork[1] = {0};

        cgges_(&jobvsl, &jobvsr, &sort, NULL, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr, &ldvsr, work,
               &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, -4, "cgges_ rejects sorting without a select callback");
    }

    TEST_CASE("1x1 generalized Schur fallback with selected ratio");
    {
        char jobvsl = 'V';
        char jobvsr = 'V';
        char sort = 'S';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer sdim = -1;
        integer lwork = 8;
        integer info = -1;
        fcomplex_t a[1] = {{6.0F, 0.0F}};
        fcomplex_t b[1] = {{2.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        fcomplex_t work[8] = {{0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        logical bwork[1] = {0};

        cgges_(&jobvsl, &jobvsr, &sort, fb_select_positive_ratio, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl,
               vsr, &ldvsr, work, &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cgges_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "cgges_ counts selected eigenvalues");
        ASSERT_EQ_FLT(alpha[0].r, 6.0F, 1.0E-5F, "cgges_ returns alpha real part");
        ASSERT_EQ_FLT(alpha[0].i, 0.0F, 1.0E-5F, "cgges_ returns alpha imaginary part");
        ASSERT_EQ_FLT(beta[0].r, 2.0F, 1.0E-5F, "cgges_ returns beta real part");
        ASSERT_EQ_FLT(beta[0].i, 0.0F, 1.0E-5F, "cgges_ returns beta imaginary part");
        ASSERT_EQ_FLT(vsl[0].r, 1.0F, 1.0E-5F, "cgges_ returns left Schur vector real part");
        ASSERT_EQ_FLT(vsl[0].i, 0.0F, 1.0E-5F, "cgges_ returns left Schur vector imaginary part");
        ASSERT_EQ_FLT(vsr[0].r, 1.0F, 1.0E-5F, "cgges_ returns right Schur vector real part");
        ASSERT_EQ_FLT(vsr[0].i, 0.0F, 1.0E-5F, "cgges_ returns right Schur vector imaginary part");
        ASSERT_EQ_INT(bwork[0], 1, "cgges_ marks selected eigenvalue in bwork");
    }

    TEST_CASE("1x1 generalized Schur fallback with rejected ratio");
    {
        char jobvsl = 'V';
        char jobvsr = 'V';
        char sort = 'S';
        integer n = 1;
        integer lda = 1;
        integer ldb = 1;
        integer ldvsl = 1;
        integer ldvsr = 1;
        integer sdim = -1;
        integer lwork = 8;
        integer info = -1;
        fcomplex_t a[1] = {{6.0F, 0.0F}};
        fcomplex_t b[1] = {{2.0F, 0.0F}};
        fcomplex_t alpha[1] = {{0.0F, 0.0F}};
        fcomplex_t beta[1] = {{0.0F, 0.0F}};
        fcomplex_t vsl[1] = {{0.0F, 0.0F}};
        fcomplex_t vsr[1] = {{0.0F, 0.0F}};
        fcomplex_t work[8] = {{0.0F, 0.0F}};
        real rwork[8] = {0.0F};
        logical bwork[1] = {0};

        cgges_(&jobvsl, &jobvsr, &sort, fb_select_negative_ratio, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl,
               vsr, &ldvsr, work, &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "cgges_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "cgges_ reports no selected eigenvalues");
        ASSERT_EQ_FLT(alpha[0].r, 6.0F, 1.0E-5F, "cgges_ preserves rejected alpha real part");
        ASSERT_EQ_FLT(beta[0].r, 2.0F, 1.0E-5F, "cgges_ preserves rejected beta real part");
        ASSERT_EQ_FLT(vsl[0].r, 1.0F, 1.0E-5F, "cgges_ keeps left Schur vector identity real part");
        ASSERT_EQ_FLT(vsr[0].r, 1.0F, 1.0E-5F, "cgges_ keeps right Schur vector identity real part");
        ASSERT_EQ_INT(bwork[0], 0, "cgges_ marks rejected eigenvalue in bwork");
    }
}

int main(void) {
    srand(42);
    test_cgges_basic();
    print_test_summary("cgges_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
