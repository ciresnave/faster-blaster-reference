/* Focused tests for dlasd2_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasd2_(const int *nl, const int *nr, const int *sqre, int *k, double *d, double *z, double *alpha,
                    double *beta, double *u, const int *ldu, double *vt, const int *ldvt, double *dsigma, double *u2,
                    const int *ldu2, double *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq,
                    int *coltyp, int *info);

static void test_dlasd2_basic(void) {
    TEST_SUITE("dlasd2_ basic");

    TEST_CASE("Rejects invalid split sizes");
    {
        int nl = 0;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        double d[3] = {0.0, 0.0, 0.0};
        double z[3] = {0.0, 0.0, 0.0};
        double alpha = 0.0;
        double beta = 0.0;
        double u[4] = {0.0};
        int ldu = 2;
        double vt[4] = {0.0};
        int ldvt = 2;
        double dsigma[4] = {0.0, 0.0, 0.0, 0.0};
        double u2[4] = {0.0};
        int ldu2 = 2;
        double vt2[4] = {0.0};
        int ldvt2 = 2;
        int idxp[4] = {0, 0, 0, 0};
        int idx[4] = {0, 0, 0, 0};
        int idxc[4] = {0, 0, 0, 0};
        int idxq[4] = {0, 0, 0, 0};
        int coltyp[4] = {0, 0, 0, 0};
        int info = 0;

        dlasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);
        ASSERT_EQ_INT(info, -1, "dlasd2 invalid nl");

        nl = 1;
        nr = 0;
        info = 0;
        dlasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);
        ASSERT_EQ_INT(info, -2, "dlasd2 invalid nr");
    }

    TEST_CASE("Merges left and right singular values with the middle value");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        double d[3] = {1.0, 99.0, 2.0};
        double z[3] = {0.0, 0.0, 0.0};
        double alpha = 3.0;
        double beta = 0.0;
        double u[4] = {0.0};
        int ldu = 2;
        double vt[4] = {0.0};
        int ldvt = 2;
        double dsigma[4] = {0.0, 0.0, 0.0, 0.0};
        double u2[4] = {0.0};
        int ldu2 = 2;
        double vt2[4] = {0.0};
        int ldvt2 = 2;
        int idxp[4] = {0, 0, 0, 0};
        int idx[4] = {-1, -1, -1, -1};
        int idxc[4] = {0, 0, 0, 0};
        int idxq[4] = {0, 0, 0, 0};
        int coltyp[4] = {-1, -1, -1, -1};
        int info = 0;

        dlasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "dlasd2 merge info");
        ASSERT_EQ_INT(k, 3, "dlasd2 merge k");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0e-12, "dlasd2 first merged value");
        ASSERT_EQ_DBL(d[1], 2.0, 1.0e-12, "dlasd2 second merged value");
        ASSERT_EQ_DBL(d[2], 3.0, 1.0e-12, "dlasd2 middle value appended");
        ASSERT_EQ_INT(idx[0], 0, "dlasd2 first source index");
        ASSERT_EQ_INT(idx[1], 2, "dlasd2 second source index");
        ASSERT_EQ_INT(idx[2], 1, "dlasd2 alpha source index");
        ASSERT_EQ_INT(coltyp[0], 1, "dlasd2 first column type");
        ASSERT_EQ_INT(coltyp[1], 2, "dlasd2 second column type");
        ASSERT_EQ_INT(coltyp[2], 3, "dlasd2 middle column type");
    }

    TEST_CASE("Deflates repeated singular values");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        int k = 0;
        double d[3] = {1.0, 99.0, 1.0};
        double z[3] = {0.0, 0.0, 0.0};
        double alpha = 1.0;
        double beta = 0.0;
        double u[4] = {0.0};
        int ldu = 2;
        double vt[4] = {0.0};
        int ldvt = 2;
        double dsigma[4] = {0.0, 0.0, 0.0, 0.0};
        double u2[4] = {0.0};
        int ldu2 = 2;
        double vt2[4] = {0.0};
        int ldvt2 = 2;
        int idxp[4] = {0, 0, 0, 0};
        int idx[4] = {-1, -1, -1, -1};
        int idxc[4] = {0, 0, 0, 0};
        int idxq[4] = {0, 0, 0, 0};
        int coltyp[4] = {-1, -1, -1, -1};
        int info = 0;

        dlasd2_(&nl, &nr, &sqre, &k, d, z, &alpha, &beta, u, &ldu, vt, &ldvt, dsigma, u2, &ldu2, vt2, &ldvt2, idxp, idx,
                idxc, idxq, coltyp, &info);

        ASSERT_EQ_INT(info, 0, "dlasd2 deflation info");
        ASSERT_EQ_INT(k, 1, "dlasd2 deflated k");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0e-12, "dlasd2 deflated singular value");
    }
}

int main(void) {
    srand(42);
    test_dlasd2_basic();
    print_test_summary("dlasd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
