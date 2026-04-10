/* Focused tests for dlasd1_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasd1_(int *nl, int *nr, int *sqre, double *d, double *alpha, double *beta, double *u, int *ldu,
                    double *vt, int *ldvt, int *idxq, int *iwork, double *work, int *info);

static void test_dlasd1_basic(void) {
    TEST_SUITE("dlasd1_ basic");

    TEST_CASE("Rejects invalid split sizes and SQRE");
    {
        int nl = 0;
        int nr = 1;
        int sqre = 0;
        double d[3] = {0.0, 0.0, 0.0};
        double alpha = 0.0;
        double beta = 0.0;
        double u[9] = {0.0};
        int ldu = 3;
        double vt[9] = {0.0};
        int ldvt = 3;
        int idxq[3] = {0, 0, 0};
        int iwork[16] = {0};
        double work[16] = {0.0};
        int info = 0;

        dlasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);
        ASSERT_EQ_INT(info, -1, "dlasd1 invalid nl");

        nl = 1;
        nr = 0;
        info = 0;
        dlasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);
        ASSERT_EQ_INT(info, -2, "dlasd1 invalid nr");

        nr = 1;
        sqre = 2;
        info = 0;
        dlasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);
        ASSERT_EQ_INT(info, -3, "dlasd1 invalid sqre");
    }

    TEST_CASE("Returns cleanly when deflation removes every singular value");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        double d[3] = {0.0, 99.0, 0.0};
        double alpha = 0.0;
        double beta = 0.0;
        double u[9] = {0.0};
        int ldu = 3;
        double vt[9] = {0.0};
        int ldvt = 3;
        int idxq[3] = {-1, -1, -1};
        int iwork[16] = {0};
        double work[16] = {0.0};
        int info = 0;

        dlasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);

        ASSERT_EQ_INT(info, 0, "dlasd1 deflated info");
        ASSERT_EQ_DBL(d[1], 0.0, 0.0, "dlasd1 inserts absolute alpha into center slot");
    }
}

int main(void) {
    srand(42);
    test_dlasd1_basic();
    print_test_summary("dlasd1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
