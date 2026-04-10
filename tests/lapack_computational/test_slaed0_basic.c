/* Focused tests for slaed0_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slaed0_(int *icompq, int *qsiz, int *n, float *d, float *e, float *q, int *ldq, float *qstore, int *ldqs,
                    float *work, int *iwork, int *info);

static void fb_build_tridiagonal_dense_f(float d0, float d1, float e0, float *a) {
    a[0] = d0;
    a[1] = e0;
    a[2] = e0;
    a[3] = d1;
}

static void fb_assert_eigenpairs_f(const float *a, const float *q, int ldq, const float *lambda, float tol,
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

static void fb_assert_orthonormal_f(const float *q, int ldq, float tol, const char *label) {
    float col0_norm = (q[0] * q[0]) + (q[1] * q[1]);
    float col1_norm = (q[0 + ldq] * q[0 + ldq]) + (q[1 + ldq] * q[1 + ldq]);
    float dot = (q[0] * q[0 + ldq]) + (q[1] * q[1 + ldq]);

    ASSERT_EQ_FLT(col0_norm, 1.0F, tol, label);
    ASSERT_EQ_FLT(col1_norm, 1.0F, tol, label);
    ASSERT_EQ_FLT(dot, 0.0F, tol, label);
}

static void test_slaed0_basic(void) {
    TEST_SUITE("slaed0_ basic");

    TEST_CASE("Rejects invalid QSIZ when accumulating dense eigenvectors");
    {
        int icompq = 1;
        int qsiz = 1;
        int n = 2;
        float d[2] = {2.0F, 3.0F};
        float e[1] = {1.0F};
        float q[4] = {0.0F, 1.0F, -1.0F, 0.0F};
        int ldq = 2;
        float qstore[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldqs = 2;
        float work[8] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        slaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, -2, "slaed0 invalid qsiz");
    }

    TEST_CASE("Computes eigenvalues only for a 2x2 tridiagonal matrix");
    {
        int icompq = 0;
        int qsiz = 0;
        int n = 2;
        float d[2] = {2.0F, 3.0F};
        float e[1] = {1.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        float qstore[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldqs = 2;
        float work[8] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        float expected0 = 0.5F * (5.0F - sqrtf(5.0F));
        float expected1 = 0.5F * (5.0F + sqrtf(5.0F));

        slaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed0 eigenvalues info");
        ASSERT_EQ_FLT(d[0], expected0, 1.0e-5F, "slaed0 smallest eigenvalue");
        ASSERT_EQ_FLT(d[1], expected1, 1.0e-5F, "slaed0 largest eigenvalue");
    }

    TEST_CASE("Computes tridiagonal eigenvectors when ICOMPQ=2");
    {
        int icompq = 2;
        int qsiz = 0;
        int n = 2;
        float d[2] = {2.0F, 3.0F};
        float e[1] = {1.0F};
        float q[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldq = 2;
        float qstore[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldqs = 2;
        float work[8] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        float dense[4];

        fb_build_tridiagonal_dense_f(2.0F, 3.0F, 1.0F, dense);
        slaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed0 tridiagonal eigenvectors info");
        fb_assert_orthonormal_f(q, ldq, 1.0e-4F, "slaed0 orthonormal eigenvectors");
        fb_assert_eigenpairs_f(dense, q, ldq, d, 1.0e-4F, "slaed0 eigenpair residual");
    }

    TEST_CASE("Accumulates eigenvectors of the original dense matrix when ICOMPQ=1");
    {
        int icompq = 1;
        int qsiz = 2;
        int n = 2;
        float d[2] = {2.0F, 3.0F};
        float e[1] = {1.0F};
        float q[4] = {0.0F, 1.0F, -1.0F, 0.0F};
        int ldq = 2;
        float qstore[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int ldqs = 2;
        float work[8] = {0.0F};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        float dense[4] = {3.0F, -1.0F, -1.0F, 2.0F};

        slaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "slaed0 accumulated eigenvectors info");
        fb_assert_orthonormal_f(q, ldq, 1.0e-4F, "slaed0 accumulated vectors orthonormal");
        fb_assert_orthonormal_f(qstore, ldqs, 1.0e-4F, "slaed0 tridiagonal vectors orthonormal");
        fb_assert_eigenpairs_f(dense, q, ldq, d, 1.0e-4F, "slaed0 dense eigenpair residual");
    }
}

int main(void) {
    srand(42);
    test_slaed0_basic();
    print_test_summary("slaed0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
