/* Focused tests for dlaed7_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, double *d, double *q, int *ldq, int *indxq, double *rho, int *cutpnt, double *qstore, int *qptr, int *prmptr, int *perm, int *givptr, int *givcol, double *givnum, double *work, int *iwork, int *info);

static void test_dlaed7_basic(void) {
    TEST_SUITE("dlaed7_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        int icompq = 2;
        int n = 0;
        int qsiz = 0;
        int tlvls = 0;
        int curlvl = 0;
        int curpbm = 0;
        double d[1] = {0.0};
        double q[1] = {0.0};
        int ldq = 1;
        int indxq[1] = {0};
        double rho = 0.0;
        int cutpnt = 0;
        double qstore[1] = {0.0};
        int qptr[4] = {0, 0, 0, 0};
        int prmptr[4] = {0, 0, 0, 0};
        int perm[4] = {0, 0, 0, 0};
        int givptr[4] = {0, 0, 0, 0};
        int givcol[8] = {0};
        double givnum[8] = {0.0};
        double work[4] = {0.0};
        int iwork[4] = {0, 0, 0, 0};
        int info = 0;

        dlaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "dlaed7 invalid icompq");
    }

    TEST_CASE("Rejects invalid CUTPNT");
    {
        int icompq = 0;
        int n = 3;
        int qsiz = 3;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        double d[3] = {3.0, 1.0, 2.0};
        double q[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        double rho = 0.5;
        int cutpnt = 0;
        double qstore[16] = {0.0};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        double givnum[16] = {0.0};
        double work[32] = {0.0};
        int iwork[16] = {0};
        int info = 0;

        dlaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, -12, "dlaed7 invalid cutpnt");
    }

    TEST_CASE("Rejects invalid QSIZ and LDQ when eigenvectors are requested");
    {
        int icompq = 1;
        int n = 3;
        int qsiz = 2;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        double d[3] = {3.0, 1.0, 2.0};
        double q[9] = {0.0};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        double rho = 0.5;
        int cutpnt = 1;
        double qstore[16] = {0.0};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        double givnum[16] = {0.0};
        double work[32] = {0.0};
        int iwork[16] = {0};
        int info = 0;

        dlaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);
        ASSERT_EQ_INT(info, -3, "dlaed7 invalid qsiz");

        qsiz = 3;
        ldq = 2;
        info = 0;
        dlaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);
        ASSERT_EQ_INT(info, -9, "dlaed7 invalid ldq");
    }

    TEST_CASE("Sorts eigenvalues and tracks one-based permutation");
    {
        int icompq = 0;
        int n = 3;
        int qsiz = 3;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        double d[3] = {3.0, 1.0, 2.0};
        double q[9] = {0.0};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        double rho = 0.5;
        int cutpnt = 1;
        double qstore[16] = {0.0};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        double givnum[16] = {0.0};
        double work[32] = {0.0};
        int iwork[16] = {0};
        int info = 0;

        dlaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed7 sort info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0e-12, "dlaed7 sorted d0");
        ASSERT_EQ_DBL(d[1], 2.0, 1.0e-12, "dlaed7 sorted d1");
        ASSERT_EQ_DBL(d[2], 3.0, 1.0e-12, "dlaed7 sorted d2");
        ASSERT_EQ_INT(indxq[0], 2, "dlaed7 permutation 0");
        ASSERT_EQ_INT(indxq[1], 3, "dlaed7 permutation 1");
        ASSERT_EQ_INT(indxq[2], 1, "dlaed7 permutation 2");
    }

    TEST_CASE("Reorders Q columns consistently when ICOMPQ is one");
    {
        int icompq = 1;
        int n = 3;
        int qsiz = 3;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        double d[3] = {3.0, 1.0, 2.0};
        double q[9] = {10.0, 11.0, 12.0, 20.0, 21.0, 22.0, 30.0, 31.0, 32.0};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        double rho = 0.5;
        int cutpnt = 1;
        double qstore[16] = {0.0};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        double givnum[16] = {0.0};
        double work[32] = {0.0};
        int iwork[16] = {0};
        int info = 0;

        dlaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed7 reorder q info");
        ASSERT_EQ_DBL(q[0], 20.0, 1.0e-12, "dlaed7 q col0 row0");
        ASSERT_EQ_DBL(q[1], 21.0, 1.0e-12, "dlaed7 q col0 row1");
        ASSERT_EQ_DBL(q[2], 22.0, 1.0e-12, "dlaed7 q col0 row2");
        ASSERT_EQ_DBL(q[3], 30.0, 1.0e-12, "dlaed7 q col1 row0");
        ASSERT_EQ_DBL(q[6], 10.0, 1.0e-12, "dlaed7 q col2 row0");
    }

    TEST_CASE("leaf level marks qptr givptr and prmptr entries");
    {
        int icompq = 0;
        int n = 2;
        int qsiz = 2;
        int tlvls = 2;
        int curlvl = 2;
        int curpbm = 1;
        double d[2] = {2.0, 1.0};
        double q[4] = {0.0};
        int ldq = 2;
        int indxq[2] = {0, 0};
        double rho = 0.5;
        int cutpnt = 1;
        double qstore[8] = {0.0};
        int qptr[16] = {0};
        int prmptr[16] = {0};
        int perm[16] = {0};
        int givptr[16] = {0};
        int givcol[16] = {0};
        double givnum[16] = {0.0};
        double work[16] = {0.0};
        int iwork[16] = {0};
        int info = 0;

        dlaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed7 leaf info");
        ASSERT_EQ_INT(qptr[8], 1, "dlaed7 leaf qptr entry");
        ASSERT_EQ_INT(givptr[8], 1, "dlaed7 leaf givptr entry");
        ASSERT_EQ_INT(prmptr[8], 1, "dlaed7 leaf prmptr entry");
    }
}

int main(void) {
    srand(42);
    test_dlaed7_basic();
    print_test_summary("dlaed7_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
