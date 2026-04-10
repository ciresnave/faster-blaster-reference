/* Focused tests for slasdq_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float *vt,
                    int *ldvt, float *u, int *ldu, float *c, int *ldc, float *work, int *info);

static void test_slasdq_basic(void) {
    TEST_SUITE("slasdq_ basic");

    TEST_CASE("Rejects invalid SQRE");
    {
        char uplo = 'U';
        int sqre = 2;
        int n = 3;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[3] = {-1.0F, 2.0F, -3.0F};
        float e[3] = {0.0F};
        float vt[9] = {0.0F};
        int ldvt = 3;
        float u[1] = {0.0F};
        int ldu = 0;
        float c[1] = {0.0F};
        int ldc = 0;
        float work[8] = {0.0F};
        int info = 0;

        slasdq_(&uplo, &sqre, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, -4, "slasdq invalid sqre");
    }

    TEST_CASE("Normalizes singular values to non-negative entries");
    {
        char uplo = 'U';
        int sqre = 0;
        int n = 3;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        float d[3] = {-1.5F, 2.0F, -3.5F};
        float e[3] = {0.0F};
        float vt[9] = {0.0F};
        int ldvt = 3;
        float u[1] = {0.0F};
        int ldu = 0;
        float c[1] = {0.0F};
        int ldc = 0;
        float work[8] = {0.0F};
        int info = -1;

        slasdq_(&uplo, &sqre, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, 0, "slasdq active info");
        ASSERT_EQ_FLT(d[0], 1.5F, 0.0F, "slasdq abs d0");
        ASSERT_EQ_FLT(d[1], 2.0F, 0.0F, "slasdq preserves positive d1");
        ASSERT_EQ_FLT(d[2], 3.5F, 0.0F, "slasdq abs d2");
    }
}

int main(void) {
    srand(42);
    test_slasdq_basic();
    print_test_summary("slasdq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
