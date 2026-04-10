/* Focused tests for slaed1_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slaed1_(int *n, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt, float *work,
                    int *iwork, int *info);

static void fb_assert_orthonormal_slaed1_f(const float *q, int ldq, float tol, const char *label) {
    float col0_norm = (q[0] * q[0]) + (q[1] * q[1]);
    float col1_norm = (q[0 + ldq] * q[0 + ldq]) + (q[1 + ldq] * q[1 + ldq]);
    float dot = (q[0] * q[0 + ldq]) + (q[1] * q[1 + ldq]);

    ASSERT_EQ_FLT(col0_norm, 1.0F, tol, label);
    ASSERT_EQ_FLT(col1_norm, 1.0F, tol, label);
    ASSERT_EQ_FLT(dot, 0.0F, tol, label);
}

static void fb_assert_eigenpairs_slaed1_f(const float *a, const float *q, int ldq, const float *lambda, float tol,
                                          const char *label) {
    for (int col = 0; col < 2; ++col) {
        float x0 = q[0 + (col * ldq)];
        float x1 = q[1 + (col * ldq)];
        float y0 = (a[0] * x0) + (a[2] * x1);
        float y1 = (a[1] * x0) + (a[3] * x1);

        ASSERT_EQ_FLT(y0, lambda[col] * x0, tol, label);
        ASSERT_EQ_FLT(y1, lambda[col] * x1, tol, label);
    }
}

static void fb_build_dense_slaed1_f(const float *q_input, int ldq, const float *d_input, float rho, int cutpnt,
                                    float *dense) {
    float z0 = q_input[cutpnt - 1];
    float z1 = q_input[cutpnt + ldq];
    float merged[4] = {
        d_input[0] + (rho * z0 * z0),
        rho * z0 * z1,
        rho * z0 * z1,
        d_input[1] + (rho * z1 * z1),
    };

    dense[0] = (q_input[0] * ((merged[0] * q_input[0]) + (merged[2] * q_input[1]))) +
               (q_input[2] * ((merged[1] * q_input[0]) + (merged[3] * q_input[1])));
    dense[1] = (q_input[1] * ((merged[0] * q_input[0]) + (merged[2] * q_input[1]))) +
               (q_input[3] * ((merged[1] * q_input[0]) + (merged[3] * q_input[1])));
    dense[2] = (q_input[0] * ((merged[0] * q_input[2]) + (merged[2] * q_input[3]))) +
               (q_input[2] * ((merged[1] * q_input[2]) + (merged[3] * q_input[3])));
    dense[3] = (q_input[1] * ((merged[0] * q_input[2]) + (merged[2] * q_input[3]))) +
               (q_input[3] * ((merged[1] * q_input[2]) + (merged[3] * q_input[3])));
}

static void test_slaed1_basic(void) {
    TEST_SUITE("slaed1_ basic");

    TEST_CASE("Rejects invalid CUTPNT");
    {
        int n = 2;
        float d[2] = {1.0F, 3.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 2;
        int indxq[2] = {1, 2};
        float rho = 1.0F;
        int cutpnt = 0;
        float work[24] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        slaed1_(&n, d, q, &ldq, indxq, &rho, &cutpnt, work, iwork, &info);

        ASSERT_EQ_INT(info, -7, "slaed1 invalid cutpnt");
    }

    TEST_CASE("Merges a 2x2 rank-one update from identity subproblems");
    {
        int n = 2;
        float d[2] = {1.0F, 3.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        int ldq = 2;
        int indxq[2] = {1, 2};
        float rho = 1.0F;
        int cutpnt = 1;
        float work[24] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        float dense[4] = {2.0F, 1.0F, 1.0F, 4.0F};

        slaed1_(&n, d, q, &ldq, indxq, &rho, &cutpnt, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed1 info");
        ASSERT_EQ_FLT(d[0], 3.0F - sqrtf(2.0F), 1.0e-5F, "slaed1 smallest eigenvalue");
        ASSERT_EQ_FLT(d[1], 3.0F + sqrtf(2.0F), 1.0e-5F, "slaed1 largest eigenvalue");
        ASSERT_EQ_INT(indxq[0], 1, "slaed1 first permutation entry");
        ASSERT_EQ_INT(indxq[1], 2, "slaed1 second permutation entry");
        fb_assert_orthonormal_slaed1_f(q, ldq, 1.0e-4F, "slaed1 orthonormal vectors");
        fb_assert_eigenpairs_slaed1_f(dense, q, ldq, d, 1.0e-4F, "slaed1 eigenpair residual");
    }

    TEST_CASE("Accumulates the merged eigenvectors through the input basis");
    {
        int n = 2;
        float d[2] = {1.0F, 3.0F};
        float d_input[2] = {1.0F, 3.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, -1.0F};
        float q_input[4] = {1.0F, 0.0F, 0.0F, -1.0F};
        int ldq = 2;
        int indxq[2] = {1, 2};
        float rho = 1.0F;
        int cutpnt = 1;
        float work[24] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        float dense[4];

        fb_build_dense_slaed1_f(q_input, ldq, d_input, rho, cutpnt, dense);

        slaed1_(&n, d, q, &ldq, indxq, &rho, &cutpnt, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed1 accumulated basis info");
        fb_assert_orthonormal_slaed1_f(q, ldq, 1.0e-4F, "slaed1 accumulated vectors orthonormal");
        fb_assert_eigenpairs_slaed1_f(dense, q, ldq, d, 1.0e-4F, "slaed1 accumulated eigenpair residual");
    }
}

int main(void) {
    srand(42);
    test_slaed1_basic();
    print_test_summary("slaed1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
