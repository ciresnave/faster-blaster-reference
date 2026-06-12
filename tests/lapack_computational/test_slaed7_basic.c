/* Focused tests for slaed7_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt, float *qstore, int *qptr, int *prmptr, int *perm, int *givptr, int *givcol, float *givnum, float *work, int *iwork, int *info);

static void test_slaed7_basic(void) {
    TEST_SUITE("slaed7_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        int icompq = 2;
        int n = 0;
        int qsiz = 0;
        int tlvls = 0;
        int curlvl = 0;
        int curpbm = 0;
        float d[1] = {0.0F};
        float q[1] = {0.0F};
        int ldq = 1;
        int indxq[1] = {0};
        float rho = 0.0F;
        int cutpnt = 0;
        float qstore[1] = {0.0F};
        int qptr[4] = {0, 0, 0, 0};
        int prmptr[4] = {0, 0, 0, 0};
        int perm[4] = {0, 0, 0, 0};
        int givptr[4] = {0, 0, 0, 0};
        int givcol[8] = {0};
        float givnum[8] = {0.0F};
        float work[4] = {0.0F};
        int iwork[4] = {0, 0, 0, 0};
        int info = 0;

        slaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "slaed7 invalid icompq");
    }

    TEST_CASE("Rejects invalid CUTPNT");
    {
        int icompq = 0;
        int n = 3;
        int qsiz = 3;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        float d[3] = {3.0F, 1.0F, 2.0F};
        float q[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        float rho = 0.5F;
        int cutpnt = 0;
        float qstore[16] = {0.0F};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        float givnum[16] = {0.0F};
        float work[32] = {0.0F};
        int iwork[16] = {0};
        int info = 0;

        slaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, -12, "slaed7 invalid cutpnt");
    }

    TEST_CASE("Rejects invalid QSIZ and LDQ when eigenvectors are requested");
    {
        int icompq = 1;
        int n = 3;
        int qsiz = 2;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        float d[3] = {3.0F, 1.0F, 2.0F};
        float q[9] = {0.0F};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        float rho = 0.5F;
        int cutpnt = 1;
        float qstore[16] = {0.0F};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        float givnum[16] = {0.0F};
        float work[32] = {0.0F};
        int iwork[16] = {0};
        int info = 0;

        slaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);
        ASSERT_EQ_INT(info, -3, "slaed7 invalid qsiz");

        qsiz = 3;
        ldq = 2;
        info = 0;
        slaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);
        ASSERT_EQ_INT(info, -9, "slaed7 invalid ldq");
    }

    TEST_CASE("Sorts eigenvalues and tracks one-based permutation");
    {
        int icompq = 0;
        int n = 3;
        int qsiz = 3;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        float d[3] = {3.0F, 1.0F, 2.0F};
        float q[9] = {0.0F};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        float rho = 0.5F;
        int cutpnt = 1;
        float qstore[16] = {0.0F};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        float givnum[16] = {0.0F};
        float work[32] = {0.0F};
        int iwork[16] = {0};
        int info = 0;

        slaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed7 sort info");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0e-6F, "slaed7 sorted d0");
        ASSERT_EQ_FLT(d[1], 2.0F, 1.0e-6F, "slaed7 sorted d1");
        ASSERT_EQ_FLT(d[2], 3.0F, 1.0e-6F, "slaed7 sorted d2");
        ASSERT_EQ_INT(indxq[0], 2, "slaed7 permutation 0");
        ASSERT_EQ_INT(indxq[1], 3, "slaed7 permutation 1");
        ASSERT_EQ_INT(indxq[2], 1, "slaed7 permutation 2");
    }

    TEST_CASE("Reorders Q columns consistently when ICOMPQ is one");
    {
        int icompq = 1;
        int n = 3;
        int qsiz = 3;
        int tlvls = 1;
        int curlvl = 1;
        int curpbm = 0;
        float d[3] = {3.0F, 1.0F, 2.0F};
        float q[9] = {10.0F, 11.0F, 12.0F, 20.0F, 21.0F, 22.0F, 30.0F, 31.0F, 32.0F};
        int ldq = 3;
        int indxq[3] = {0, 0, 0};
        float rho = 0.5F;
        int cutpnt = 1;
        float qstore[16] = {0.0F};
        int qptr[8] = {0};
        int prmptr[8] = {0};
        int perm[8] = {0};
        int givptr[8] = {0};
        int givcol[16] = {0};
        float givnum[16] = {0.0F};
        float work[32] = {0.0F};
        int iwork[16] = {0};
        int info = 0;

        slaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed7 reorder q info");
        ASSERT_EQ_FLT(q[0], 20.0F, 1.0e-6F, "slaed7 q col0 row0");
        ASSERT_EQ_FLT(q[1], 21.0F, 1.0e-6F, "slaed7 q col0 row1");
        ASSERT_EQ_FLT(q[2], 22.0F, 1.0e-6F, "slaed7 q col0 row2");
        ASSERT_EQ_FLT(q[3], 30.0F, 1.0e-6F, "slaed7 q col1 row0");
        ASSERT_EQ_FLT(q[6], 10.0F, 1.0e-6F, "slaed7 q col2 row0");
    }

    TEST_CASE("leaf level marks qptr givptr and prmptr entries");
    {
        int icompq = 0;
        int n = 2;
        int qsiz = 2;
        int tlvls = 2;
        int curlvl = 2;
        int curpbm = 1;
        float d[2] = {2.0F, 1.0F};
        float q[4] = {0.0F};
        int ldq = 2;
        int indxq[2] = {0, 0};
        float rho = 0.5F;
        int cutpnt = 1;
        float qstore[8] = {0.0F};
        int qptr[16] = {0};
        int prmptr[16] = {0};
        int perm[16] = {0};
        int givptr[16] = {0};
        int givcol[16] = {0};
        float givnum[16] = {0.0F};
        float work[16] = {0.0F};
        int iwork[16] = {0};
        int info = 0;

        slaed7_(&icompq, &n, &qsiz, &tlvls, &curlvl, &curpbm, d, q, &ldq, indxq, &rho, &cutpnt, qstore, qptr, prmptr,
                perm, givptr, givcol, givnum, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed7 leaf info");
        ASSERT_EQ_INT(qptr[8], 1, "slaed7 leaf qptr entry");
        ASSERT_EQ_INT(givptr[8], 1, "slaed7 leaf givptr entry");
        ASSERT_EQ_INT(prmptr[8], 1, "slaed7 leaf prmptr entry");
    }
}

int main(void) {
    srand(42);
    test_slaed7_basic();
    print_test_summary("slaed7_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
