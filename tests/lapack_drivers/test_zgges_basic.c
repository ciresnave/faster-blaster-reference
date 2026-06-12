#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef int logical;
typedef double doublereal;

typedef struct {
    doublereal r;
    doublereal i;
} dcomplex_t;

typedef logical (*zgges_sel_t)(dcomplex_t *, dcomplex_t *);

extern void zgges_(char *jobvsl, char *jobvsr, char *sort, zgges_sel_t selctg, integer *n, dcomplex_t *a, integer *lda,
                   dcomplex_t *b, integer *ldb, integer *sdim, dcomplex_t *alpha, dcomplex_t *beta, dcomplex_t *vsl,
                   integer *ldvsl, dcomplex_t *vsr, integer *ldvsr, dcomplex_t *work, integer *lwork, doublereal *rwork,
                   logical *bwork, integer *info);

static logical fb_select_positive_ratio(dcomplex_t *alpha, dcomplex_t *beta) {
    return fabs(beta->r) > 1.0E-12 && fabs(beta->i) <= 1.0E-12 && (alpha->r / beta->r) > 0.0;
}

static logical fb_select_negative_ratio(dcomplex_t *alpha, dcomplex_t *beta) {
    return fabs(beta->r) > 1.0E-12 && fabs(beta->i) <= 1.0E-12 && (alpha->r / beta->r) < 0.0;
}

static void test_zgges_basic(void) {
    TEST_SUITE("zgges_ basic");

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
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{1.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        dcomplex_t work[1] = {{0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        logical bwork[1] = {0};

        zgges_(&jobvsl, &jobvsr, &sort, NULL, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr, &ldvsr, work,
               &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zgges_ workspace query succeeds");
        ASSERT_TRUE(work[0].r >= 1.0, "zgges_ reports workspace");
        ASSERT_EQ_DBL(work[0].i, 0.0, 1.0E-12, "zgges_ workspace query keeps imaginary part zero");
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
        dcomplex_t a[1] = {{2.0, 0.0}};
        dcomplex_t b[1] = {{1.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        dcomplex_t work[8] = {{0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        logical bwork[1] = {0};

        zgges_(&jobvsl, &jobvsr, &sort, NULL, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl, vsr, &ldvsr, work,
               &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, -4, "zgges_ rejects sorting without a select callback");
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
        dcomplex_t a[1] = {{6.0, 0.0}};
        dcomplex_t b[1] = {{2.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        dcomplex_t work[8] = {{0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        logical bwork[1] = {0};

        zgges_(&jobvsl, &jobvsr, &sort, fb_select_positive_ratio, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl,
               vsr, &ldvsr, work, &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zgges_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "zgges_ counts selected eigenvalues");
        ASSERT_EQ_DBL(alpha[0].r, 6.0, 1.0E-12, "zgges_ returns alpha real part");
        ASSERT_EQ_DBL(alpha[0].i, 0.0, 1.0E-12, "zgges_ returns alpha imaginary part");
        ASSERT_EQ_DBL(beta[0].r, 2.0, 1.0E-12, "zgges_ returns beta real part");
        ASSERT_EQ_DBL(beta[0].i, 0.0, 1.0E-12, "zgges_ returns beta imaginary part");
        ASSERT_EQ_DBL(vsl[0].r, 1.0, 1.0E-12, "zgges_ returns left Schur vector real part");
        ASSERT_EQ_DBL(vsl[0].i, 0.0, 1.0E-12, "zgges_ returns left Schur vector imaginary part");
        ASSERT_EQ_DBL(vsr[0].r, 1.0, 1.0E-12, "zgges_ returns right Schur vector real part");
        ASSERT_EQ_DBL(vsr[0].i, 0.0, 1.0E-12, "zgges_ returns right Schur vector imaginary part");
        ASSERT_EQ_INT(bwork[0], 1, "zgges_ marks selected eigenvalue in bwork");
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
        dcomplex_t a[1] = {{6.0, 0.0}};
        dcomplex_t b[1] = {{2.0, 0.0}};
        dcomplex_t alpha[1] = {{0.0, 0.0}};
        dcomplex_t beta[1] = {{0.0, 0.0}};
        dcomplex_t vsl[1] = {{0.0, 0.0}};
        dcomplex_t vsr[1] = {{0.0, 0.0}};
        dcomplex_t work[8] = {{0.0, 0.0}};
        doublereal rwork[8] = {0.0};
        logical bwork[1] = {0};

        zgges_(&jobvsl, &jobvsr, &sort, fb_select_negative_ratio, &n, a, &lda, b, &ldb, &sdim, alpha, beta, vsl, &ldvsl,
               vsr, &ldvsr, work, &lwork, rwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "zgges_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "zgges_ reports no selected eigenvalues");
        ASSERT_EQ_DBL(alpha[0].r, 6.0, 1.0E-12, "zgges_ preserves rejected alpha real part");
        ASSERT_EQ_DBL(beta[0].r, 2.0, 1.0E-12, "zgges_ preserves rejected beta real part");
        ASSERT_EQ_DBL(vsl[0].r, 1.0, 1.0E-12, "zgges_ keeps left Schur vector identity real part");
        ASSERT_EQ_DBL(vsr[0].r, 1.0, 1.0E-12, "zgges_ keeps right Schur vector identity real part");
        ASSERT_EQ_INT(bwork[0], 0, "zgges_ marks rejected eigenvalue in bwork");
    }
}

int main(void) {
    srand(42);
    test_zgges_basic();
    print_test_summary("zgges_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
