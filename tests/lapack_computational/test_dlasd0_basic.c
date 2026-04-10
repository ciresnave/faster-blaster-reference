/* Focused tests for dlasd0_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasd0_(const int *n, const int *sqre, double *d, const double *e, double *u, const int *ldu, double *vt,
                    const int *ldvt, const int *smlsiz, int *iwork, double *work, int *info);

static void test_dlasd0_basic(void) {
    TEST_SUITE("dlasd0_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        int sqre = 0;
        double d[1] = {1.0};
        double e[1] = {2.0};
        double u[1] = {3.0};
        int ldu = 1;
        double vt[1] = {4.0};
        int ldvt = 1;
        int smlsiz = 3;
        int iwork[1] = {0};
        double work[1] = {0.0};
        int info = 0;

        dlasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);

        ASSERT_EQ_INT(info, -1, "dlasd0 invalid n");
    }

    TEST_CASE("Rejects invalid SQRE");
    {
        int n = 1;
        int sqre = 2;
        double d[1] = {1.0};
        double e[1] = {2.0};
        double u[1] = {3.0};
        int ldu = 1;
        double vt[1] = {4.0};
        int ldvt = 1;
        int smlsiz = 3;
        int iwork[1] = {0};
        double work[1] = {0.0};
        int info = 0;

        dlasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);

        ASSERT_EQ_INT(info, -2, "dlasd0 invalid sqre");
    }

    TEST_CASE("Rejects undersized leading dimensions and smlsiz");
    {
        int n = 1;
        int sqre = 0;
        double d[1] = {1.0};
        double e[1] = {2.0};
        double u[1] = {3.0};
        int ldu = 0;
        double vt[1] = {4.0};
        int ldvt = 1;
        int smlsiz = 3;
        int iwork[1] = {0};
        double work[1] = {0.0};
        int info = 0;

        dlasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);
        ASSERT_EQ_INT(info, -6, "dlasd0 invalid ldu");

        ldu = 1;
        ldvt = 0;
        info = 0;
        dlasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);
        ASSERT_EQ_INT(info, -8, "dlasd0 invalid ldvt");

        ldvt = 1;
        smlsiz = 2;
        info = 0;
        dlasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);
        ASSERT_EQ_INT(info, -9, "dlasd0 invalid smlsiz");
    }

    TEST_CASE("Quick-returns for zero-sized input");
    {
        int n = 0;
        int sqre = 0;
        double d[1] = {7.0};
        double e[1] = {8.0};
        double u[1] = {9.0};
        int ldu = 0;
        double vt[1] = {10.0};
        int ldvt = 0;
        int smlsiz = 3;
        int iwork[1] = {0};
        double work[1] = {11.0};
        int info = -1;

        dlasd0_(&n, &sqre, d, e, u, &ldu, vt, &ldvt, &smlsiz, iwork, work, &info);

        ASSERT_EQ_INT(info, 0, "dlasd0 quick-return info");
        ASSERT_EQ_DBL(d[0], 7.0, 0.0, "dlasd0 leaves d untouched on quick return");
        ASSERT_EQ_DBL(u[0], 9.0, 0.0, "dlasd0 leaves u untouched on quick return");
        ASSERT_EQ_DBL(vt[0], 10.0, 0.0, "dlasd0 leaves vt untouched on quick return");
    }
}

int main(void) {
    srand(42);
    test_dlasd0_basic();
    print_test_summary("dlasd0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
