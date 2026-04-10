/* Focused tests for slaed3_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slaed3_(int *k, int *n, int *n1, float *d, float *q, int *ldq, float *rho, float *dlamda, float *q2,
                    int *indx, int *ctot, float *w, float *s, int *info);

static void fb_assert_orthonormal_slaed3_f(const float *q, int ldq, float tol, const char *label) {
    float col0_norm = (q[0] * q[0]) + (q[1] * q[1]);
    float col1_norm = (q[0 + ldq] * q[0 + ldq]) + (q[1 + ldq] * q[1 + ldq]);
    float dot = (q[0] * q[0 + ldq]) + (q[1] * q[1 + ldq]);

    ASSERT_EQ_FLT(col0_norm, 1.0F, tol, label);
    ASSERT_EQ_FLT(col1_norm, 1.0F, tol, label);
    ASSERT_EQ_FLT(dot, 0.0F, tol, label);
}

static void fb_assert_eigenpairs_slaed3_f(const float *a, const float *q, int ldq, const float *lambda, float tol,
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

static void test_slaed3_basic(void) {
    TEST_SUITE("slaed3_ basic");

    TEST_CASE("Rejects invalid K");
    {
        int k = -1;
        int n = 2;
        int n1 = 1;
        float d[2] = {0.0F, 0.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        float rho = 1.0F;
        float dlamda[2] = {1.0F, 4.0F};
        float q2[2] = {1.0F, 1.0F};
        int indx[2] = {1, 2};
        int ctot[4] = {1, 0, 1, 0};
        float w[2] = {1.0F, 1.0F};
        float s[8] = {0.0F};
        int info = 0;

        slaed3_(&k, &n, &n1, d, q, &ldq, &rho, dlamda, q2, indx, ctot, w, s, &info);

        ASSERT_EQ_INT(info, -1, "slaed3 invalid k");
    }

    TEST_CASE("Builds the repaired 2x2 eigensystem");
    {
        const float root_half = 0.7071067811865475244F;
        int k = 2;
        int n = 2;
        int n1 = 1;
        float d[2] = {0.0F, 0.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        float rho = 2.0F;
        float dlamda[2] = {1.0F, 4.0F};
        float q2[2] = {1.0F, 1.0F};
        int indx[2] = {1, 2};
        int ctot[4] = {1, 0, 1, 0};
        float w[2] = {root_half, root_half};
        float s[8] = {0.0F};
        int info = 0;
        float dense[4] = {2.0F, 1.0F, 1.0F, 5.0F};

        slaed3_(&k, &n, &n1, d, q, &ldq, &rho, dlamda, q2, indx, ctot, w, s, &info);

        ASSERT_EQ_INT(info, 0, "slaed3 info");
        ASSERT_EQ_FLT(d[0], 0.5F * (7.0F - sqrtf(13.0F)), 1.0e-5F, "slaed3 first eigenvalue");
        ASSERT_EQ_FLT(d[1], 0.5F * (7.0F + sqrtf(13.0F)), 1.0e-5F, "slaed3 second eigenvalue");
        fb_assert_orthonormal_slaed3_f(q, ldq, 1.0e-4F, "slaed3 orthonormal vectors");
        fb_assert_eigenpairs_slaed3_f(dense, q, ldq, d, 1.0e-4F, "slaed3 eigenpair residual");
    }

    TEST_CASE("Expands a type-2 split eigenvector");
    {
        const float root_half = 0.7071067811865475244F;
        int k = 1;
        int n = 2;
        int n1 = 1;
        float d[2] = {0.0F, 0.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        float rho = 0.5F;
        float dlamda[1] = {2.0F};
        float q2[2] = {root_half, root_half};
        int indx[1] = {1};
        int ctot[4] = {0, 1, 0, 0};
        float w[1] = {1.0F};
        float s[4] = {0.0F};
        int info = 0;

        slaed3_(&k, &n, &n1, d, q, &ldq, &rho, dlamda, q2, indx, ctot, w, s, &info);

        ASSERT_EQ_INT(info, 0, "slaed3 type-2 info");
        ASSERT_EQ_FLT(d[0], 2.5F, 1.0e-6F, "slaed3 type-2 eigenvalue");
        ASSERT_EQ_FLT(q[0], root_half, 1.0e-6F, "slaed3 type-2 first component");
        ASSERT_EQ_FLT(q[1], root_half, 1.0e-6F, "slaed3 type-2 second component");
    }
}

int main(void) {
    srand(42);
    test_slaed3_basic();
    print_test_summary("slaed3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
