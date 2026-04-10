/* Focused tests for slasd3_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slasd3_(const int *nl, const int *nr, const int *sqre, const int *k, float *d, float *q, const int *ldq,
                    float *dsigma, float *u, const int *ldu, float *u2, const int *ldu2, float *vt, const int *ldvt,
                    float *vt2, const int *ldvt2, int *idxc, int *ctypes, float *z, int *info);

static void test_slasd3_basic(void) {
    TEST_SUITE("slasd3_ basic");

    TEST_CASE("Rejects negative K");
    {
        int nl = 1;
        int nr = 0;
        int sqre = 0;
        int k = -1;
        float d[2] = {0.0F, 0.0F};
        float q[4] = {0.0F};
        int ldq = 2;
        float dsigma[2] = {1.0F, 2.0F};
        float u[4] = {0.0F};
        int ldu = 2;
        float u2[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldu2 = 2;
        float vt[4] = {0.0F};
        int ldvt = 2;
        float vt2[4] = {0.0F};
        int ldvt2 = 2;
        int idxc[2] = {0, 1};
        int ctypes[2] = {0, 0};
        float z[2] = {0.0F, 0.0F};
        int info = 0;

        slasd3_(&nl, &nr, &sqre, &k, d, q, &ldq, dsigma, u, &ldu, u2, &ldu2, vt, &ldvt, vt2, &ldvt2, idxc, ctypes, z,
                &info);

        ASSERT_EQ_INT(info, -4, "slasd3 invalid k");
    }

    TEST_CASE("Quick-returns when K is zero");
    {
        int nl = 1;
        int nr = 0;
        int sqre = 0;
        int k = 0;
        float d[2] = {7.0F, 8.0F};
        float q[4] = {0.0F};
        int ldq = 2;
        float dsigma[2] = {1.0F, 2.0F};
        float u[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        int ldu = 2;
        float u2[4] = {0.0F};
        int ldu2 = 2;
        float vt[4] = {0.0F};
        int ldvt = 2;
        float vt2[4] = {0.0F};
        int ldvt2 = 2;
        int idxc[2] = {0, 1};
        int ctypes[2] = {0, 0};
        float z[2] = {0.0F, 0.0F};
        int info = -1;

        slasd3_(&nl, &nr, &sqre, &k, d, q, &ldq, dsigma, u, &ldu, u2, &ldu2, vt, &ldvt, vt2, &ldvt2, idxc, ctypes, z,
                &info);

        ASSERT_EQ_INT(info, 0, "slasd3 quick-return info");
        ASSERT_EQ_FLT(d[0], 7.0F, 0.0F, "slasd3 leaves d untouched");
        ASSERT_EQ_FLT(u[3], 4.0F, 0.0F, "slasd3 leaves u untouched");
    }

    TEST_CASE("Copies DSIGMA and normalizes columns from U2");
    {
        int nl = 1;
        int nr = 0;
        int sqre = 0;
        int k = 2;
        float d[2] = {-1.0F, -1.0F};
        float q[4] = {0.0F};
        int ldq = 2;
        float dsigma[2] = {2.0F, 5.0F};
        float u[4] = {0.0F};
        int ldu = 2;
        float u2[4] = {3.0F, 4.0F, 0.0F, 5.0F};
        int ldu2 = 2;
        float vt[4] = {0.0F};
        int ldvt = 2;
        float vt2[4] = {0.0F};
        int ldvt2 = 2;
        int idxc[2] = {0, 1};
        int ctypes[2] = {1, 2};
        float z[2] = {1.0F, 2.0F};
        int info = 0;
        float norm0;
        float norm1;

        slasd3_(&nl, &nr, &sqre, &k, d, q, &ldq, dsigma, u, &ldu, u2, &ldu2, vt, &ldvt, vt2, &ldvt2, idxc, ctypes, z,
                &info);

        norm0 = sqrtf(u[0] * u[0] + u[1] * u[1]);
        norm1 = sqrtf(u[2] * u[2] + u[3] * u[3]);

        ASSERT_EQ_INT(info, 0, "slasd3 active info");
        ASSERT_EQ_FLT(d[0], 2.0F, 0.0F, "slasd3 copies first singular value");
        ASSERT_EQ_FLT(d[1], 5.0F, 0.0F, "slasd3 copies second singular value");
        ASSERT_EQ_FLT(u[0], 0.6F, 1.0e-6F, "slasd3 normalizes first column entry 0");
        ASSERT_EQ_FLT(u[1], 0.8F, 1.0e-6F, "slasd3 normalizes first column entry 1");
        ASSERT_EQ_FLT(u[2], 0.0F, 1.0e-6F, "slasd3 normalizes second column entry 0");
        ASSERT_EQ_FLT(u[3], 1.0F, 1.0e-6F, "slasd3 normalizes second column entry 1");
        ASSERT_EQ_FLT(norm0, 1.0F, 1.0e-6F, "slasd3 first column norm");
        ASSERT_EQ_FLT(norm1, 1.0F, 1.0e-6F, "slasd3 second column norm");
    }
}

int main(void) {
    srand(42);
    test_slasd3_basic();
    print_test_summary("slasd3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
