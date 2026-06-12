#include "../test_common.h"
#include <stdlib.h>

typedef int integer;
typedef int logical;
typedef double doublereal;

typedef logical (*dgges_sel_t)(doublereal *, doublereal *, doublereal *);

extern void dgges_(char *jobvsl, char *jobvsr, char *sort, dgges_sel_t selctg, integer *n, doublereal *a, integer *lda,
                   doublereal *b, integer *ldb, integer *sdim, doublereal *alphar, doublereal *alphai, doublereal *beta,
                   doublereal *vsl, integer *ldvsl, doublereal *vsr, integer *ldvsr, doublereal *work, integer *lwork,
                   logical *bwork, integer *info);

static logical fb_select_positive_ratio(doublereal *alphar, doublereal *alphai, doublereal *beta) {
    (void)alphai;
    return fabs(*beta) > 1.0E-12 && (*alphar / *beta) > 0.0;
}

static logical fb_select_negative_ratio(doublereal *alphar, doublereal *alphai, doublereal *beta) {
    (void)alphai;
    return fabs(*beta) > 1.0E-12 && (*alphar / *beta) < 0.0;
}

static void test_dgges_basic(void) {
    TEST_SUITE("dgges_ basic");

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
        doublereal a[1] = {2.0};
        doublereal b[1] = {1.0};
        doublereal alphar[1] = {0.0};
        doublereal alphai[1] = {0.0};
        doublereal beta[1] = {0.0};
        doublereal vsl[1] = {0.0};
        doublereal vsr[1] = {0.0};
        doublereal work[1] = {0.0};
        logical bwork[1] = {0};

        dgges_(&jobvsl, &jobvsr, &sort, NULL, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl, vsr,
               &ldvsr, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "dgges_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dgges_ reports workspace");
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
        integer lwork = 32;
        integer info = -1;
        doublereal a[1] = {2.0};
        doublereal b[1] = {1.0};
        doublereal alphar[1] = {0.0};
        doublereal alphai[1] = {0.0};
        doublereal beta[1] = {0.0};
        doublereal vsl[1] = {0.0};
        doublereal vsr[1] = {0.0};
        doublereal work[32] = {0.0};
        logical bwork[1] = {0};

        dgges_(&jobvsl, &jobvsr, &sort, NULL, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl, vsr,
               &ldvsr, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, -4, "dgges_ rejects sorting without a select callback");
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
        integer lwork = 32;
        integer info = -1;
        doublereal a[1] = {6.0};
        doublereal b[1] = {2.0};
        doublereal alphar[1] = {0.0};
        doublereal alphai[1] = {0.0};
        doublereal beta[1] = {0.0};
        doublereal vsl[1] = {0.0};
        doublereal vsr[1] = {0.0};
        doublereal work[32] = {0.0};
        logical bwork[1] = {0};

        dgges_(&jobvsl, &jobvsr, &sort, fb_select_positive_ratio, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta,
               vsl, &ldvsl, vsr, &ldvsr, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "dgges_ selected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 1, "dgges_ counts selected eigenvalues");
        ASSERT_EQ_DBL(alphar[0], 6.0, 1.0E-12, "dgges_ returns alpha real part");
        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0E-12, "dgges_ returns alpha imaginary part");
        ASSERT_EQ_DBL(beta[0], 2.0, 1.0E-12, "dgges_ returns beta");
        ASSERT_EQ_DBL(vsl[0], 1.0, 1.0E-12, "dgges_ returns left Schur vector identity");
        ASSERT_EQ_DBL(vsr[0], 1.0, 1.0E-12, "dgges_ returns right Schur vector identity");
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
        integer lwork = 32;
        integer info = -1;
        doublereal a[1] = {6.0};
        doublereal b[1] = {2.0};
        doublereal alphar[1] = {0.0};
        doublereal alphai[1] = {0.0};
        doublereal beta[1] = {0.0};
        doublereal vsl[1] = {0.0};
        doublereal vsr[1] = {0.0};
        doublereal work[32] = {0.0};
        logical bwork[1] = {0};

        dgges_(&jobvsl, &jobvsr, &sort, fb_select_negative_ratio, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta,
               vsl, &ldvsl, vsr, &ldvsr, work, &lwork, bwork, &info);

        ASSERT_EQ_INT(info, 0, "dgges_ rejected 1x1 fallback succeeds");
        ASSERT_EQ_INT(sdim, 0, "dgges_ reports no selected eigenvalues");
        ASSERT_EQ_DBL(alphar[0], 6.0, 1.0E-12, "dgges_ preserves rejected alpha real part");
        ASSERT_EQ_DBL(beta[0], 2.0, 1.0E-12, "dgges_ preserves rejected beta");
        ASSERT_EQ_DBL(vsl[0], 1.0, 1.0E-12, "dgges_ keeps left Schur vector identity");
        ASSERT_EQ_DBL(vsr[0], 1.0, 1.0E-12, "dgges_ keeps right Schur vector identity");
    }
}

int main(void) {
    srand(42);
    test_dgges_basic();
    print_test_summary("dgges_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
