/* Focused tests for dlasda_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasda_(int *icompq, int *smlsiz, int *n, int *sqre, double *d, double *e, double *u, int *ldu, double *vt,
                    int *ldvt, int *k, double *difl, double *difr, double *z, double *zw, double *work, int *iwork,
                    int *info);

static void test_dlasda_basic(void) {
    TEST_SUITE("dlasda_ basic");

    TEST_CASE("Rejects undersized SMLSIZ");
    {
        int icompq = 0;
        int smlsiz = 2;
        int n = 4;
        int sqre = 0;
        double d[4] = {0.0};
        double e[4] = {0.0};
        double u[16] = {0.0};
        int ldu = 4;
        double vt[16] = {0.0};
        int ldvt = 4;
        int k = -1;
        double difl[4] = {0.0};
        double difr[4] = {0.0};
        double z[4] = {0.0};
        double zw[4] = {0.0};
        double work[16] = {0.0};
        int iwork[8] = {0};
        int info = 0;

        dlasda_(&icompq, &smlsiz, &n, &sqre, d, e, u, &ldu, vt, &ldvt, &k, difl, difr, z, zw, work, iwork, &info);

        ASSERT_EQ_INT(info, -2, "dlasda invalid smlsiz");
    }

    TEST_CASE("Returns the midpoint split count for active input");
    {
        int icompq = 1;
        int smlsiz = 3;
        int n = 6;
        int sqre = 0;
        double d[6] = {0.0};
        double e[6] = {0.0};
        double u[36] = {0.0};
        int ldu = 6;
        double vt[36] = {0.0};
        int ldvt = 6;
        int k = -1;
        double difl[6] = {0.0};
        double difr[6] = {0.0};
        double z[6] = {0.0};
        double zw[6] = {0.0};
        double work[40] = {0.0};
        int iwork[20] = {0};
        int info = -1;

        dlasda_(&icompq, &smlsiz, &n, &sqre, d, e, u, &ldu, vt, &ldvt, &k, difl, difr, z, zw, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlasda active info");
        ASSERT_EQ_INT(k, 3, "dlasda midpoint split count");
    }
}

int main(void) {
    srand(42);
    test_dlasda_basic();
    print_test_summary("dlasda_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
