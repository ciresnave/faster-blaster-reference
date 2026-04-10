/* Focused tests for dlaed0_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlaed0_(int *icompq, int *qsiz, int *n, double *d, double *e, double *q, int *ldq, double *qstore,
                    int *ldqs, double *work, int *iwork, int *info);

static void fb_build_tridiagonal_dense_d(double d0, double d1, double e0, double *a) {
    a[0] = d0;
    a[1] = e0;
    a[2] = e0;
    a[3] = d1;
}

static void fb_assert_eigenpairs_d(const double *a, const double *q, int ldq, const double *lambda, double tol,
                                   const char *label) {
    for (int col = 0; col < 2; ++col) {
        double x0 = q[0 + (col * ldq)];
        double x1 = q[1 + (col * ldq)];
        double y0 = (a[0] * x0) + (a[2] * x1);
        double y1 = (a[1] * x0) + (a[3] * x1);

        ASSERT_EQ_DBL(y0, lambda[col] * x0, tol, label);
        ASSERT_EQ_DBL(y1, lambda[col] * x1, tol, label);
    }
}

static void fb_assert_orthonormal_d(const double *q, int ldq, double tol, const char *label) {
    double col0_norm = (q[0] * q[0]) + (q[1] * q[1]);
    double col1_norm = (q[0 + ldq] * q[0 + ldq]) + (q[1 + ldq] * q[1 + ldq]);
    double dot = (q[0] * q[0 + ldq]) + (q[1] * q[1 + ldq]);

    ASSERT_EQ_DBL(col0_norm, 1.0, tol, label);
    ASSERT_EQ_DBL(col1_norm, 1.0, tol, label);
    ASSERT_EQ_DBL(dot, 0.0, tol, label);
}

static void test_dlaed0_basic(void) {
    TEST_SUITE("dlaed0_ basic");

    TEST_CASE("Rejects invalid QSIZ when accumulating dense eigenvectors");
    {
        int icompq = 1;
        int qsiz = 1;
        int n = 2;
        double d[2] = {2.0, 3.0};
        double e[1] = {1.0};
        double q[4] = {0.0, 1.0, -1.0, 0.0};
        int ldq = 2;
        double qstore[4] = {0.0, 0.0, 0.0, 0.0};
        int ldqs = 2;
        double work[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        dlaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, -2, "dlaed0 invalid qsiz");
    }

    TEST_CASE("Computes eigenvalues only for a 2x2 tridiagonal matrix");
    {
        int icompq = 0;
        int qsiz = 0;
        int n = 2;
        double d[2] = {2.0, 3.0};
        double e[1] = {1.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        double qstore[4] = {0.0, 0.0, 0.0, 0.0};
        int ldqs = 2;
        double work[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        double expected0 = 0.5 * (5.0 - sqrt(5.0));
        double expected1 = 0.5 * (5.0 + sqrt(5.0));

        dlaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed0 eigenvalues info");
        ASSERT_EQ_DBL(d[0], expected0, 1.0e-12, "dlaed0 smallest eigenvalue");
        ASSERT_EQ_DBL(d[1], expected1, 1.0e-12, "dlaed0 largest eigenvalue");
    }

    TEST_CASE("Computes tridiagonal eigenvectors when ICOMPQ=2");
    {
        int icompq = 2;
        int qsiz = 0;
        int n = 2;
        double d[2] = {2.0, 3.0};
        double e[1] = {1.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        double qstore[4] = {0.0, 0.0, 0.0, 0.0};
        int ldqs = 2;
        double work[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        double dense[4];

        fb_build_tridiagonal_dense_d(2.0, 3.0, 1.0, dense);
        dlaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed0 tridiagonal eigenvectors info");
        fb_assert_orthonormal_d(q, ldq, 1.0e-12, "dlaed0 orthonormal eigenvectors");
        fb_assert_eigenpairs_d(dense, q, ldq, d, 1.0e-12, "dlaed0 eigenpair residual");
    }

    TEST_CASE("Accumulates eigenvectors of the original dense matrix when ICOMPQ=1");
    {
        int icompq = 1;
        int qsiz = 2;
        int n = 2;
        double d[2] = {2.0, 3.0};
        double e[1] = {1.0};
        double q[4] = {0.0, 1.0, -1.0, 0.0};
        int ldq = 2;
        double qstore[4] = {0.0, 0.0, 0.0, 0.0};
        int ldqs = 2;
        double work[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        double dense[4] = {3.0, -1.0, -1.0, 2.0};

        dlaed0_(&icompq, &qsiz, &n, d, e, q, &ldq, qstore, &ldqs, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed0 accumulated eigenvectors info");
        fb_assert_orthonormal_d(q, ldq, 1.0e-12, "dlaed0 accumulated vectors orthonormal");
        fb_assert_orthonormal_d(qstore, ldqs, 1.0e-12, "dlaed0 tridiagonal vectors orthonormal");
        fb_assert_eigenpairs_d(dense, q, ldq, d, 1.0e-12, "dlaed0 dense eigenpair residual");
    }
}

int main(void) {
    srand(42);
    test_dlaed0_basic();
    print_test_summary("dlaed0_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
