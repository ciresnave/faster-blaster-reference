/* Focused tests for dlaed8_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlaed8_(int *icompq, int *k, int *n, int *qsiz, double *d, double *q, int *ldq, int *indxq, double *rho,
                    int *cutpnt, double *z, double *dlamda, double *q2, int *ldq2, double *w, int *perm, int *givptr,
                    int *givcol, double *givnum, int *indxp, int *indx, int *info);

static void test_dlaed8_basic(void) {
    TEST_SUITE("dlaed8_ basic");

    TEST_CASE("Rejects invalid QSIZ when ICOMPQ=1");
    {
        int icompq = 1;
        int k = 0;
        int n = 2;
        int qsiz = 1;
        double d[2] = {3.0, 1.0};
        double q[4] = {10.0, 11.0, 20.0, 21.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0;
        int cutpnt = 1;
        double z[2] = {1.0, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double q2[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq2 = 2;
        double w[2] = {0.0, 0.0};
        int perm[2] = {0, 0};
        int givptr = 99;
        int givcol[4] = {0, 0, 0, 0};
        double givnum[4] = {0.0, 0.0, 0.0, 0.0};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        dlaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, -4, "dlaed8 invalid qsiz");
    }

    TEST_CASE("Fully deflates when the rank-one update is tiny");
    {
        int icompq = 1;
        int k = -1;
        int n = 2;
        int qsiz = 2;
        double d[2] = {3.0, 1.0};
        double q[4] = {10.0, 11.0, 20.0, 21.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0e-24;
        int cutpnt = 1;
        double z[2] = {1.0, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double q2[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq2 = 2;
        double w[2] = {0.0, 0.0};
        int perm[2] = {0, 0};
        int givptr = 99;
        int givcol[4] = {0, 0, 0, 0};
        double givnum[4] = {0.0, 0.0, 0.0, 0.0};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        dlaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, 0, "dlaed8 full deflation info");
        ASSERT_EQ_INT(k, 0, "dlaed8 full deflation k");
        ASSERT_EQ_INT(givptr, 0, "dlaed8 full deflation givptr");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0e-12, "dlaed8 sorted first eigenvalue");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0e-12, "dlaed8 sorted second eigenvalue");
        ASSERT_EQ_INT(perm[0], 2, "dlaed8 first permutation");
        ASSERT_EQ_INT(perm[1], 1, "dlaed8 second permutation");
        ASSERT_EQ_DBL(q[0], 20.0, 1.0e-12, "dlaed8 reordered q first column");
        ASSERT_EQ_DBL(q[1], 21.0, 1.0e-12, "dlaed8 reordered q first column row2");
    }

    TEST_CASE("Deflates a tiny Z component without using a Givens rotation");
    {
        int icompq = 0;
        int k = -1;
        int n = 2;
        int qsiz = 0;
        double d[2] = {3.0, 1.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0;
        int cutpnt = 1;
        double z[2] = {1.0e-24, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double q2[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq2 = 2;
        double w[2] = {0.0, 0.0};
        int perm[2] = {0, 0};
        int givptr = 99;
        int givcol[4] = {0, 0, 0, 0};
        double givnum[4] = {0.0, 0.0, 0.0, 0.0};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        dlaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, 0, "dlaed8 tiny-z info");
        ASSERT_EQ_INT(k, 1, "dlaed8 tiny-z k");
        ASSERT_EQ_INT(givptr, 0, "dlaed8 tiny-z givptr");
        ASSERT_EQ_DBL(dlamda[0], 1.0, 1.0e-12, "dlaed8 tiny-z surviving eigenvalue");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0e-12, "dlaed8 tiny-z deflated eigenvalue");
        ASSERT_EQ_INT(perm[0], 2, "dlaed8 tiny-z first permutation");
    }

    TEST_CASE("Deflates close eigenvalues with a recorded Givens rotation");
    {
        int icompq = 1;
        int k = -1;
        int n = 2;
        int qsiz = 2;
        double d[2] = {1.0, 1.0 + 1.0e-15};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        int ldq = 2;
        int indxq[2] = {1, 1};
        double rho = 1.0;
        int cutpnt = 1;
        double z[2] = {1.0, 1.0};
        double dlamda[2] = {0.0, 0.0};
        double q2[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq2 = 2;
        double w[2] = {0.0, 0.0};
        int perm[2] = {0, 0};
        int givptr = 0;
        int givcol[4] = {0, 0, 0, 0};
        double givnum[4] = {0.0, 0.0, 0.0, 0.0};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        dlaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, 0, "dlaed8 close-eigenvalue info");
        ASSERT_EQ_INT(k, 1, "dlaed8 close-eigenvalue k");
        ASSERT_EQ_INT(givptr, 1, "dlaed8 close-eigenvalue givptr");
        ASSERT_EQ_INT(givcol[0], 1, "dlaed8 first givcol entry");
        ASSERT_EQ_INT(givcol[1], 2, "dlaed8 second givcol entry");
        ASSERT_TRUE(fabs(((givnum[0] * givnum[0]) + (givnum[1] * givnum[1])) - 1.0) < 1.0e-12,
                    "dlaed8 Givens coefficients normalized");
    }
}

int main(void) {
    srand(42);
    test_dlaed8_basic();
    print_test_summary("dlaed8_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
