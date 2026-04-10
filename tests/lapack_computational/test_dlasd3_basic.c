/* Focused tests for dlasd3_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlasd3_(int *nl, int *nr, int *sqre, int *k, double *d, double *q, int *ldq, double *dsigma, double *u,
                    int *ldu, double *u2, int *ldu2, double *vt, int *ldvt, double *vt2, int *ldvt2, int *idxc,
                    int *ctot, double *z, int *info);

static void test_dlasd3_basic(void) {
    TEST_SUITE("dlasd3_ basic");

    TEST_CASE("Rejects negative K");
    {
        int nl = 1;
        int nr = 0;
        int sqre = 0;
        int k = -1;
        double d[2] = {0.0, 0.0};
        double q[4] = {0.0};
        int ldq = 2;
        double dsigma[2] = {1.0, 2.0};
        double u[4] = {0.0};
        int ldu = 2;
        double u2[4] = {1.0, 0.0, 0.0, 1.0};
        int ldu2 = 2;
        double vt[4] = {0.0};
        int ldvt = 2;
        double vt2[4] = {0.0};
        int ldvt2 = 2;
        int idxc[2] = {0, 1};
        int ctot[2] = {0, 0};
        double z[2] = {0.0, 0.0};
        int info = 0;

        dlasd3_(&nl, &nr, &sqre, &k, d, q, &ldq, dsigma, u, &ldu, u2, &ldu2, vt, &ldvt, vt2, &ldvt2, idxc, ctot, z,
                &info);

        ASSERT_EQ_INT(info, -4, "dlasd3 invalid k");
    }

    TEST_CASE("Quick-returns when K is zero");
    {
        int nl = 1;
        int nr = 0;
        int sqre = 0;
        int k = 0;
        double d[2] = {7.0, 8.0};
        double q[4] = {0.0};
        int ldq = 2;
        double dsigma[2] = {1.0, 2.0};
        double u[4] = {1.0, 2.0, 3.0, 4.0};
        int ldu = 2;
        double u2[4] = {0.0};
        int ldu2 = 2;
        double vt[4] = {0.0};
        int ldvt = 2;
        double vt2[4] = {0.0};
        int ldvt2 = 2;
        int idxc[2] = {0, 1};
        int ctot[2] = {0, 0};
        double z[2] = {0.0, 0.0};
        int info = -1;

        dlasd3_(&nl, &nr, &sqre, &k, d, q, &ldq, dsigma, u, &ldu, u2, &ldu2, vt, &ldvt, vt2, &ldvt2, idxc, ctot, z,
                &info);

        ASSERT_EQ_INT(info, 0, "dlasd3 quick-return info");
        ASSERT_EQ_DBL(d[0], 7.0, 0.0, "dlasd3 leaves d untouched");
        ASSERT_EQ_DBL(u[3], 4.0, 0.0, "dlasd3 leaves u untouched");
    }

    TEST_CASE("Copies DSIGMA and normalizes columns from U2");
    {
        int nl = 1;
        int nr = 0;
        int sqre = 0;
        int k = 2;
        double d[2] = {-1.0, -1.0};
        double q[4] = {0.0};
        int ldq = 2;
        double dsigma[2] = {2.0, 5.0};
        double u[4] = {0.0};
        int ldu = 2;
        double u2[4] = {3.0, 4.0, 0.0, 5.0};
        int ldu2 = 2;
        double vt[4] = {0.0};
        int ldvt = 2;
        double vt2[4] = {0.0};
        int ldvt2 = 2;
        int idxc[2] = {0, 1};
        int ctot[2] = {1, 2};
        double z[2] = {1.0, 2.0};
        int info = 0;
        double norm0;
        double norm1;

        dlasd3_(&nl, &nr, &sqre, &k, d, q, &ldq, dsigma, u, &ldu, u2, &ldu2, vt, &ldvt, vt2, &ldvt2, idxc, ctot, z,
                &info);

        norm0 = sqrt(u[0] * u[0] + u[1] * u[1]);
        norm1 = sqrt(u[2] * u[2] + u[3] * u[3]);

        ASSERT_EQ_INT(info, 0, "dlasd3 active info");
        ASSERT_EQ_DBL(d[0], 2.0, 0.0, "dlasd3 copies first singular value");
        ASSERT_EQ_DBL(d[1], 5.0, 0.0, "dlasd3 copies second singular value");
        ASSERT_EQ_DBL(u[0], 0.6, 1.0e-12, "dlasd3 normalizes first column entry 0");
        ASSERT_EQ_DBL(u[1], 0.8, 1.0e-12, "dlasd3 normalizes first column entry 1");
        ASSERT_EQ_DBL(u[2], 0.0, 1.0e-12, "dlasd3 normalizes second column entry 0");
        ASSERT_EQ_DBL(u[3], 1.0, 1.0e-12, "dlasd3 normalizes second column entry 1");
        ASSERT_EQ_DBL(norm0, 1.0, 1.0e-12, "dlasd3 first column norm");
        ASSERT_EQ_DBL(norm1, 1.0, 1.0e-12, "dlasd3 second column norm");
    }
}

int main(void) {
    srand(42);
    test_dlasd3_basic();
    print_test_summary("dlasd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
