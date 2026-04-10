/* Focused tests for slasda_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasda_(int *icompq, int *smlsiz, int *n, int *sqre, float *d, float *e, float *u, int *ldu, float *vt,
                    int *ldvt, int *k, float *difl, float *difr, float *z, float *zw, float *work, int *iwork,
                    int *info);

static void test_slasda_basic(void) {
    TEST_SUITE("slasda_ basic");

    TEST_CASE("Rejects invalid ICOMPQ");
    {
        int icompq = 4;
        int smlsiz = 3;
        int n = 4;
        int sqre = 0;
        float d[4] = {0.0F};
        float e[4] = {0.0F};
        float u[16] = {0.0F};
        int ldu = 4;
        float vt[16] = {0.0F};
        int ldvt = 4;
        int k = -1;
        float difl[4] = {0.0F};
        float difr[4] = {0.0F};
        float z[4] = {0.0F};
        float zw[4] = {0.0F};
        float work[16] = {0.0F};
        int iwork[8] = {0};
        int info = 0;

        slasda_(&icompq, &smlsiz, &n, &sqre, d, e, u, &ldu, vt, &ldvt, &k, difl, difr, z, zw, work, iwork, &info);

        ASSERT_EQ_INT(info, -1, "slasda invalid icompq");
    }

    TEST_CASE("Returns the midpoint split count for active input");
    {
        int icompq = 0;
        int smlsiz = 3;
        int n = 5;
        int sqre = 1;
        float d[5] = {0.0F};
        float e[5] = {0.0F};
        float u[25] = {0.0F};
        int ldu = 5;
        float vt[25] = {0.0F};
        int ldvt = 5;
        int k = -1;
        float difl[5] = {0.0F};
        float difr[5] = {0.0F};
        float z[5] = {0.0F};
        float zw[5] = {0.0F};
        float work[32] = {0.0F};
        int iwork[16] = {0};
        int info = -1;

        slasda_(&icompq, &smlsiz, &n, &sqre, d, e, u, &ldu, vt, &ldvt, &k, difl, difr, z, zw, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slasda active info");
        ASSERT_EQ_INT(k, 2, "slasda midpoint split count");
    }
}

int main(void) {
    srand(42);
    test_slasda_basic();
    print_test_summary("slasda_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
