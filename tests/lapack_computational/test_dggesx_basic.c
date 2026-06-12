/* Test for dggesx_ */
#include "../test_common.h"
#include <stdlib.h>

typedef int (*dggesx_sel_t)(double *, double *, double *);
extern void dggesx_(char *jobvsl, char *jobvsr, char *sort, dggesx_sel_t selctg, char *sense, int *n, double *a,
                    int *lda, double *b, int *ldb, int *sdim, double *alphar, double *alphai, double *beta, double *vsl,
                    int *ldvsl, double *vsr, int *ldvsr, double *rconde, double *rcondv, double *work, int *lwork,
                    int *iwork, int *liwork, int *bwork, int *info);

static int select_positive_ratio(double *alphar, double *alphai, double *beta) {
    (void)alphai;
    return *beta != 0.0 && (*alphar / *beta) > 0.0;
}

static void test_dggesx_basic(void) {
    TEST_SUITE("dggesx_ basic");

    TEST_CASE("Workspace query");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int sdim = 0;
        int ldvsl = 1;
        int ldvsr = 1;
        int lwork = -1;
        int liwork = -1;
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {1.0};
        double alphar[1] = {0.0};
        double alphai[1] = {0.0};
        double beta[1] = {0.0};
        double vsl[1] = {0.0};
        double vsr[1] = {0.0};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[2] = {0.0};
        int iwork[1] = {0};
        int bwork[1] = {0};

        dggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl,
                vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "dggesx_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dggesx_ reports workspace");
        ASSERT_TRUE(iwork[0] >= 1, "dggesx_ reports integer workspace");
    }

    TEST_CASE("Sorting requires select callback");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'S';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int sdim = 0;
        int ldvsl = 1;
        int ldvsr = 1;
        int lwork = 8;
        int liwork = 1;
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {1.0};
        double alphar[1] = {0.0};
        double alphai[1] = {0.0};
        double beta[1] = {0.0};
        double vsl[1] = {0.0};
        double vsr[1] = {0.0};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[8] = {0.0};
        int iwork[1] = {0};
        int bwork[1] = {0};

        dggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl,
                vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(-4, info, "dggesx_ rejects sorting without a select callback");
    }

    TEST_CASE("Condition estimates require sorting");
    {
        char jobvsl = 'N';
        char jobvsr = 'N';
        char sort = 'N';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int sdim = 0;
        int ldvsl = 1;
        int ldvsr = 1;
        int lwork = 8;
        int liwork = 1;
        int info = -1;
        double a[1] = {2.0};
        double b[1] = {1.0};
        double alphar[1] = {0.0};
        double alphai[1] = {0.0};
        double beta[1] = {0.0};
        double vsl[1] = {0.0};
        double vsr[1] = {0.0};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[8] = {0.0};
        int iwork[1] = {0};
        int bwork[1] = {0};

        dggesx_(&jobvsl, &jobvsr, &sort, NULL, &sense, &n, a, &lda, b, &ldb, &sdim, alphar, alphai, beta, vsl, &ldvsl,
                vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(-5, info, "dggesx_ rejects condition estimates when sorting is disabled");
    }

    TEST_CASE("1x1 generalized Schur fallback");
    {
        char jobvsl = 'V';
        char jobvsr = 'V';
        char sort = 'S';
        char sense = 'B';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int sdim = -1;
        int ldvsl = 1;
        int ldvsr = 1;
        int lwork = 8;
        int liwork = 1;
        int info = -1;
        double a[1] = {6.0};
        double b[1] = {2.0};
        double alphar[1] = {0.0};
        double alphai[1] = {1.0};
        double beta[1] = {0.0};
        double vsl[1] = {0.0};
        double vsr[1] = {0.0};
        double rconde[1] = {0.0};
        double rcondv[1] = {0.0};
        double work[8] = {0.0};
        int iwork[1] = {0};
        int bwork[1] = {0};

        dggesx_(&jobvsl, &jobvsr, &sort, select_positive_ratio, &sense, &n, a, &lda, b, &ldb, &sdim, alphar, alphai,
                beta, vsl, &ldvsl, vsr, &ldvsr, rconde, rcondv, work, &lwork, iwork, &liwork, bwork, &info);

        ASSERT_EQ_INT(0, info, "dggesx_ 1x1 fallback succeeds");
        ASSERT_EQ_INT(1, sdim, "dggesx_ counts selected eigenvalues");
        ASSERT_EQ_DBL(alphar[0], 6.0, 1.0E-12, "dggesx_ returns alpha real part");
        ASSERT_EQ_DBL(alphai[0], 0.0, 1.0E-12, "dggesx_ returns alpha imaginary part");
        ASSERT_EQ_DBL(beta[0], 2.0, 1.0E-12, "dggesx_ returns beta");
        ASSERT_EQ_DBL(vsl[0], 1.0, 1.0E-12, "dggesx_ returns left Schur vector identity");
        ASSERT_EQ_DBL(vsr[0], 1.0, 1.0E-12, "dggesx_ returns right Schur vector identity");
        ASSERT_EQ_DBL(rconde[0], 1.0, 1.0E-12, "dggesx_ sets reciprocal condition estimate");
        ASSERT_EQ_DBL(rcondv[0], 1.0, 1.0E-12, "dggesx_ sets invariant-subspace condition estimate");
    }
}

int main(void) {
    srand(42);
    test_dggesx_basic();
    print_test_summary("dggesx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
