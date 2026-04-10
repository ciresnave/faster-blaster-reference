/* Focused tests for slasd0_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasd0_(const int *n, const int *sqre, float *d, const float *e, float *u, const int *ldu, float *vt,
                    const int *ldvt, const int *smlsiz, int *iwork, float *work, int *info);

static void test_slasd0_basic(void) {
    TEST_SUITE("slasd0_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        int sqre = 0;
        float d[1] = {1.0F};
        float e[1] = {2.0F};
        float u[1] = {3.0F};
        int ldu = 1;
        float vt[1] = {4.0F};
        int ldvt = 1;
        int smlsiz = 3;
        int iwork[1] = {0};
        float work[1] = {0.0F};
        int info = 0;

        slasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);

        ASSERT_EQ_INT(info, -1, "slasd0 invalid n");
    }

    TEST_CASE("Rejects invalid SQRE");
    {
        int n = 1;
        int sqre = 2;
        float d[1] = {1.0F};
        float e[1] = {2.0F};
        float u[1] = {3.0F};
        int ldu = 1;
        float vt[1] = {4.0F};
        int ldvt = 1;
        int smlsiz = 3;
        int iwork[1] = {0};
        float work[1] = {0.0F};
        int info = 0;

        slasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);

        ASSERT_EQ_INT(info, -2, "slasd0 invalid sqre");
    }

    TEST_CASE("Rejects undersized leading dimensions and smlsiz");
    {
        int n = 1;
        int sqre = 0;
        float d[1] = {1.0F};
        float e[1] = {2.0F};
        float u[1] = {3.0F};
        int ldu = 0;
        float vt[1] = {4.0F};
        int ldvt = 1;
        int smlsiz = 3;
        int iwork[1] = {0};
        float work[1] = {0.0F};
        int info = 0;

        slasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);
        ASSERT_EQ_INT(info, -6, "slasd0 invalid ldu");

        ldu = 1;
        ldvt = 0;
        info = 0;
        slasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);
        ASSERT_EQ_INT(info, -8, "slasd0 invalid ldvt");

        ldvt = 1;
        smlsiz = 2;
        info = 0;
        slasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);
        ASSERT_EQ_INT(info, -9, "slasd0 invalid smlsiz");
    }

    TEST_CASE("Quick-returns for zero-sized input");
    {
        int n = 0;
        int sqre = 0;
        float d[1] = {7.0F};
        float e[1] = {8.0F};
        float u[1] = {9.0F};
        int ldu = 0;
        float vt[1] = {10.0F};
        int ldvt = 0;
        int smlsiz = 3;
        int iwork[1] = {0};
        float work[1] = {11.0F};
        int info = -1;

        slasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);

        ASSERT_EQ_INT(info, 0, "slasd0 quick-return info");
        ASSERT_EQ_FLT(d[0], 7.0F, 0.0F, "slasd0 leaves d untouched on quick return");
        ASSERT_EQ_FLT(u[0], 9.0F, 0.0F, "slasd0 leaves u untouched on quick return");
        ASSERT_EQ_FLT(vt[0], 10.0F, 0.0F, "slasd0 leaves vt untouched on quick return");
    }
}

int main(void) {
    srand(42);
    test_slasd0_basic();
    print_test_summary("slasd0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
