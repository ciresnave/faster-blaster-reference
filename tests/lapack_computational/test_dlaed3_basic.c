/* Focused tests for dlaed3_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlaed3_(int *k, int *n, int *n1, double *d, double *q, int *ldq, double *rho, double *dlamda, double *q2,
                    int *indx, int *ctot, double *w, double *s, int *info);

static void fb_assert_orthonormal_dlaed3_f(const double *q, int ldq, double tol, const char *label) {
    double col0_norm = (q[0] * q[0]) + (q[1] * q[1]);
    double col1_norm = (q[0 + ldq] * q[0 + ldq]) + (q[1 + ldq] * q[1 + ldq]);
    double dot = (q[0] * q[0 + ldq]) + (q[1] * q[1 + ldq]);

    ASSERT_EQ_DBL(col0_norm, 1.0, tol, label);
    ASSERT_EQ_DBL(col1_norm, 1.0, tol, label);
    ASSERT_EQ_DBL(dot, 0.0, tol, label);
}

static void fb_assert_eigenpairs_dlaed3_f(const double *a, const double *q, int ldq, const double *lambda, double tol,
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

static void test_dlaed3_basic(void) {
    TEST_SUITE("dlaed3_ basic");

    TEST_CASE("Rejects invalid K");
    {
        int k = -1;
        int n = 2;
        int n1 = 1;
        double d[2] = {0.0, 0.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        double rho = 1.0;
        double dlamda[2] = {1.0, 4.0};
        double q2[2] = {1.0, 1.0};
        int indx[2] = {1, 2};
        int ctot[4] = {1, 0, 1, 0};
        double w[2] = {1.0, 1.0};
        double s[8] = {0.0};
        int info = 0;

        dlaed3_(&k, &n, &n1, d, q, &ldq, &rho, dlamda, q2, indx, ctot, w, s, &info);

        ASSERT_EQ_INT(info, -1, "dlaed3 invalid k");
    }

    TEST_CASE("Builds the repaired 2x2 eigensystem");
    {
        const double root_half = 0.7071067811865475244;
        int k = 2;
        int n = 2;
        int n1 = 1;
        double d[2] = {0.0, 0.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        double rho = 2.0;
        double dlamda[2] = {1.0, 4.0};
        double q2[2] = {1.0, 1.0};
        int indx[2] = {1, 2};
        int ctot[4] = {1, 0, 1, 0};
        double w[2] = {root_half, root_half};
        double s[8] = {0.0};
        int info = 0;
        double dense[4] = {2.0, 1.0, 1.0, 5.0};

        dlaed3_(&k, &n, &n1, d, q, &ldq, &rho, dlamda, q2, indx, ctot, w, s, &info);

        ASSERT_EQ_INT(info, 0, "dlaed3 info");
        ASSERT_EQ_DBL(d[0], 0.5 * (7.0 - sqrt(13.0)), 1.0e-12, "dlaed3 first eigenvalue");
        ASSERT_EQ_DBL(d[1], 0.5 * (7.0 + sqrt(13.0)), 1.0e-12, "dlaed3 second eigenvalue");
        fb_assert_orthonormal_dlaed3_f(q, ldq, 1.0e-10, "dlaed3 orthonormal vectors");
        fb_assert_eigenpairs_dlaed3_f(dense, q, ldq, d, 1.0e-10, "dlaed3 eigenpair residual");
    }

    TEST_CASE("Expands a type-2 split eigenvector");
    {
        const double root_half = 0.7071067811865475244;
        int k = 1;
        int n = 2;
        int n1 = 1;
        double d[2] = {0.0, 0.0};
        double q[4] = {0.0, 0.0, 0.0, 0.0};
        int ldq = 2;
        double rho = 0.5;
        double dlamda[1] = {2.0};
        double q2[2] = {root_half, root_half};
        int indx[1] = {1};
        int ctot[4] = {0, 1, 0, 0};
        double w[1] = {1.0};
        double s[4] = {0.0};
        int info = 0;

        dlaed3_(&k, &n, &n1, d, q, &ldq, &rho, dlamda, q2, indx, ctot, w, s, &info);

        ASSERT_EQ_INT(info, 0, "dlaed3 type-2 info");
        ASSERT_EQ_DBL(d[0], 2.5, 1.0e-12, "dlaed3 type-2 eigenvalue");
        ASSERT_EQ_DBL(q[0], root_half, 1.0e-12, "dlaed3 type-2 first component");
        ASSERT_EQ_DBL(q[1], root_half, 1.0e-12, "dlaed3 type-2 second component");
    }
}

int main(void) {
    srand(42);
    test_dlaed3_basic();
    print_test_summary("dlaed3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
