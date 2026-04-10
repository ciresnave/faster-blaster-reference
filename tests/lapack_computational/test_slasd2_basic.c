/* Focused tests for slasd2_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasd2_(const int *nl, const int *nr, const int *sqre, int *k, float *d, float *z, float *alpha,
                    float *beta, float *u, const int *ldu, float *vt, const int *ldvt, float *dsigma, float *u2,
                    const int *ldu2, float *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq,
                    int *coltyp, int *info);

static void test_slasd2_basic(void) {
    TEST_SUITE("slasd2_ basic");

    TEST_CASE("Rejects invalid split sizes");
    {
        int nl = 0;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        float d[3] = {0.0F, 0.0F, 0.0F};
        float z[3] = {0.0F, 0.0F, 0.0F};
        float alpha = 0.0F;
        float beta = 0.0F;
        float u[4] = {0.0F};
        int ldu = 2;
        float vt[4] = {0.0F};
        int ldvt = 2;
        float dsigma[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float u2[4] = {0.0F};
        int ldu2 = 2;
        float vt2[4] = {0.0F};
        int ldvt2 = 2;
        int idxp[4] = {0, 0, 0, 0};
        int idx[4] = {0, 0, 0, 0};
        int idxc[4] = {0, 0, 0, 0};
        int idxq[4] = {0, 0, 0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        slasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);
        ASSERT_EQ_INT(info, -1, "slasd2 invalid nl");

        nl = 1;
        nr = 0;
        info = 0;
        slasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);
        ASSERT_EQ_INT(info, -2, "slasd2 invalid nr");
    }

    TEST_CASE("Merges left and right singular values with the middle value");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        float d[3] = {1.0F, 99.0F, 2.0F};
        float z[3] = {0.0F, 0.0F, 0.0F};
        float alpha = 3.0F;
        float beta = 0.0F;
        float u[4] = {0.0F};
        int ldu = 2;
        float vt[4] = {0.0F};
        int ldvt = 2;
        float dsigma[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float u2[4] = {0.0F};
        int ldu2 = 2;
        float vt2[4] = {0.0F};
        int ldvt2 = 2;
        int idxp[4] = {0, 0, 0, 0};
        int idx[4] = {-1, -1, -1, -1};
        int idxc[4] = {0, 0, 0, 0};
        int idxq[4] = {0, 0, 0, 0};
        int coltyp[4] = {-1, -1, -1, -1};
        int info = 0;

        slasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "slasd2 merge info");
        ASSERT_EQ_INT(k, 3, "slasd2 merge k");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0e-6F, "slasd2 first merged value");
        ASSERT_EQ_FLT(d[1], 2.0F, 1.0e-6F, "slasd2 second merged value");
        ASSERT_EQ_FLT(d[2], 3.0F, 1.0e-6F, "slasd2 middle value appended");
        ASSERT_EQ_INT(idx[0], 0, "slasd2 first source index");
        ASSERT_EQ_INT(idx[1], 2, "slasd2 second source index");
        ASSERT_EQ_INT(idx[2], 1, "slasd2 alpha source index");
        ASSERT_EQ_INT(coltyp[0], 1, "slasd2 first column type");
        ASSERT_EQ_INT(coltyp[1], 2, "slasd2 second column type");
        ASSERT_EQ_INT(coltyp[2], 3, "slasd2 middle column type");
    }

    TEST_CASE("Deflates repeated singular values");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        float d[3] = {1.0F, 99.0F, 1.0F};
        float z[3] = {0.0F, 0.0F, 0.0F};
        float alpha = 1.0F;
        float beta = 0.0F;
        float u[4] = {0.0F};
        int ldu = 2;
        float vt[4] = {0.0F};
        int ldvt = 2;
        float dsigma[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float u2[4] = {0.0F};
        int ldu2 = 2;
        float vt2[4] = {0.0F};
        int ldvt2 = 2;
        int idxp[4] = {0, 0, 0, 0};
        int idx[4] = {-1, -1, -1, -1};
        int idxc[4] = {0, 0, 0, 0};
        int idxq[4] = {0, 0, 0, 0};
        int coltyp[4] = {-1, -1, -1, -1};
        int info = 0;

        slasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "slasd2 deflation info");
        ASSERT_EQ_INT(k, 1, "slasd2 deflated k");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0e-6F, "slasd2 deflated singular value");
    }
}

int main(void) {
    srand(42);
    test_slasd2_basic();
    print_test_summary("slasd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
