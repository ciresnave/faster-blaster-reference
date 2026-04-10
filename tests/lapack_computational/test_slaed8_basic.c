/* Focused tests for slaed8_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slaed8_(int *icompq, int *k, int *n, int *qsiz, float *d, float *q, int *ldq, int *indxq, float *rho,
                    int *cutpnt, float *z, float *dlamda, float *q2, int *ldq2, float *w, int *perm, int *givptr,
                    int *givcol, float *givnum, int *indxp, int *indx, int *info);

static void test_slaed8_basic(void) {
    TEST_SUITE("slaed8_ basic");

    TEST_CASE("Rejects invalid QSIZ when ICOMPQ=1");
    {
        int icompq = 1;
        int k = 0;
        int n = 2;
        int qsiz = 1;
        float d[2] = {3.0F, 1.0F};
        float q[4] = {10.0F, 11.0F, 20.0F, 21.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0F;
        int cutpnt = 1;
        float z[2] = {1.0F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float q2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq2 = 2;
        float w[2] = {0.0F, 0.0F};
        int perm[2] = {0, 0};
        int givptr = 99;
        int givcol[4] = {0, 0, 0, 0};
        float givnum[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        slaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, -4, "slaed8 invalid qsiz");
    }

    TEST_CASE("Fully deflates when the rank-one update is tiny");
    {
        int icompq = 1;
        int k = -1;
        int n = 2;
        int qsiz = 2;
        float d[2] = {3.0F, 1.0F};
        float q[4] = {10.0F, 11.0F, 20.0F, 21.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0e-12F;
        int cutpnt = 1;
        float z[2] = {1.0F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float q2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq2 = 2;
        float w[2] = {0.0F, 0.0F};
        int perm[2] = {0, 0};
        int givptr = 99;
        int givcol[4] = {0, 0, 0, 0};
        float givnum[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        slaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, 0, "slaed8 full deflation info");
        ASSERT_EQ_INT(k, 0, "slaed8 full deflation k");
        ASSERT_EQ_INT(givptr, 0, "slaed8 full deflation givptr");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0e-6F, "slaed8 sorted first eigenvalue");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0e-6F, "slaed8 sorted second eigenvalue");
        ASSERT_EQ_INT(perm[0], 2, "slaed8 first permutation");
        ASSERT_EQ_INT(perm[1], 1, "slaed8 second permutation");
        ASSERT_EQ_FLT(q[0], 20.0F, 1.0e-6F, "slaed8 reordered q first column");
        ASSERT_EQ_FLT(q[1], 21.0F, 1.0e-6F, "slaed8 reordered q first column row2");
    }

    TEST_CASE("Deflates a tiny Z component without using a Givens rotation");
    {
        int icompq = 0;
        int k = -1;
        int n = 2;
        int qsiz = 0;
        float d[2] = {3.0F, 1.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0F;
        int cutpnt = 1;
        float z[2] = {1.0e-12F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float q2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq2 = 2;
        float w[2] = {0.0F, 0.0F};
        int perm[2] = {0, 0};
        int givptr = 99;
        int givcol[4] = {0, 0, 0, 0};
        float givnum[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        slaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, 0, "slaed8 tiny-z info");
        ASSERT_EQ_INT(k, 1, "slaed8 tiny-z k");
        ASSERT_EQ_INT(givptr, 0, "slaed8 tiny-z givptr");
        ASSERT_EQ_FLT(dlamda[0], 1.0F, 1.0e-6F, "slaed8 tiny-z surviving eigenvalue");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0e-6F, "slaed8 tiny-z deflated eigenvalue");
        ASSERT_EQ_INT(perm[0], 2, "slaed8 tiny-z first permutation");
    }

    TEST_CASE("Deflates close eigenvalues with a recorded Givens rotation");
    {
        int icompq = 1;
        int k = -1;
        int n = 2;
        int qsiz = 2;
        float d[2] = {1.0F, 1.000001F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 2;
        int indxq[2] = {1, 1};
        float rho = 1.0F;
        int cutpnt = 1;
        float z[2] = {1.0F, 1.0F};
        float dlamda[2] = {0.0F, 0.0F};
        float q2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq2 = 2;
        float w[2] = {0.0F, 0.0F};
        int perm[2] = {0, 0};
        int givptr = 0;
        int givcol[4] = {0, 0, 0, 0};
        float givnum[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int indxp[2] = {0, 0};
        int indx[2] = {0, 0};
        int info = 0;

        slaed8_(&icompq, &k, &n, &qsiz, d, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, q2, &ldq2, w, perm, &givptr,
                givcol, givnum, indxp, indx, &info);

        ASSERT_EQ_INT(info, 0, "slaed8 close-eigenvalue info");
        ASSERT_EQ_INT(k, 1, "slaed8 close-eigenvalue k");
        ASSERT_EQ_INT(givptr, 1, "slaed8 close-eigenvalue givptr");
        ASSERT_EQ_INT(givcol[0], 1, "slaed8 first givcol entry");
        ASSERT_EQ_INT(givcol[1], 2, "slaed8 second givcol entry");
        ASSERT_TRUE(fabsf((givnum[0] * givnum[0]) + (givnum[1] * givnum[1]) - 1.0F) < 1.0e-4F,
                    "slaed8 Givens coefficients normalized");
    }
}

int main(void) {
    srand(42);
    test_slaed8_basic();
    print_test_summary("slaed8_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
