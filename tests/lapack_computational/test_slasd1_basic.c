/* Focused tests for slasd1_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasd1_(int *nl, int *nr, int *sqre, float *d, float *alpha, float *beta, float *u, int *ldu, float *vt,
                    int *ldvt, int *idxq, int *iwork, float *work, int *info);

static void test_slasd1_basic(void) {
    TEST_SUITE("slasd1_ basic");

    TEST_CASE("Rejects invalid split sizes and SQRE");
    {
        int nl = 0;
        int nr = 1;
        int sqre = 0;
        float d[3] = {0.0F, 0.0F, 0.0F};
        float alpha = 0.0F;
        float beta = 0.0F;
        float u[9] = {0.0F};
        int ldu = 3;
        float vt[9] = {0.0F};
        int ldvt = 3;
        int idxq[3] = {0, 0, 0};
        int iwork[16] = {0};
        float work[16] = {0.0F};
        int info = 0;

        slasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);
        ASSERT_EQ_INT(info, -1, "slasd1 invalid nl");

        nl = 1;
        nr = 0;
        info = 0;
        slasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);
        ASSERT_EQ_INT(info, -2, "slasd1 invalid nr");

        nr = 1;
        sqre = 2;
        info = 0;
        slasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);
        ASSERT_EQ_INT(info, -3, "slasd1 invalid sqre");
    }

    TEST_CASE("Returns cleanly when deflation removes every singular value");
    {
        int nl = 1;
        int nr = 1;
        int sqre = 0;
        float d[3] = {0.0F, 99.0F, 0.0F};
        float alpha = 0.0F;
        float beta = 0.0F;
        float u[9] = {0.0F};
        int ldu = 3;
        float vt[9] = {0.0F};
        int ldvt = 3;
        int idxq[3] = {-1, -1, -1};
        int iwork[16] = {0};
        float work[16] = {0.0F};
        int info = 0;

        slasd1_(&nl, &nr, &sqre, d, &alpha, &beta, u, &ldu, vt, &ldvt, idxq, iwork, work, &info);

        ASSERT_EQ_INT(info, 0, "slasd1 deflated info");
        ASSERT_EQ_FLT(d[1], 0.0F, 0.0F, "slasd1 inserts absolute alpha into center slot");
    }
}

int main(void) {
    srand(42);
    test_slasd1_basic();
    print_test_summary("slasd1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
