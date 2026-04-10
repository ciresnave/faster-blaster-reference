/* Focused tests for dlaed1_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void dlaed1_(int *n, double *d, double *q, int *ldq, int *indxq, double *rho, int *cutpnt, double *work,
                    int *iwork, int *info);

static void fb_assert_orthonormal_slaed1_d(const double *q, int ldq, double tol, const char *label) {
    double col0_norm = (q[0] * q[0]) + (q[1] * q[1]);
    double col1_norm = (q[0 + ldq] * q[0 + ldq]) + (q[1 + ldq] * q[1 + ldq]);
    double dot = (q[0] * q[0 + ldq]) + (q[1] * q[1 + ldq]);

    ASSERT_EQ_DBL(col0_norm, 1.0, tol, label);
    ASSERT_EQ_DBL(col1_norm, 1.0, tol, label);
    ASSERT_EQ_DBL(dot, 0.0, tol, label);
}

static void fb_assert_eigenpairs_slaed1_d(const double *a, const double *q, int ldq, const double *lambda, double tol,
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

static void fb_build_dense_slaed1_d(const double *q_input, int ldq, const double *d_input, double rho, int cutpnt,
                                    double *dense) {
    double z0 = q_input[cutpnt - 1];
    double z1 = q_input[cutpnt + ldq];
    double merged[4] = {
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

static void test_dlaed1_basic(void) {
    TEST_SUITE("dlaed1_ basic");

    TEST_CASE("Rejects invalid CUTPNT");
    {
        int n = 2;
        double d[2] = {1.0, 3.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        int ldq = 2;
        int indxq[2] = {1, 2};
        double rho = 1.0;
        int cutpnt = 0;
        double work[24] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                           0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;

        dlaed1_(&n, d, q, &ldq, indxq, &rho, &cutpnt, work, iwork, &info);

        ASSERT_EQ_INT(info, -7, "dlaed1 invalid cutpnt");
    }

    TEST_CASE("Merges a 2x2 rank-one update from identity subproblems");
    {
        int n = 2;
        double d[2] = {1.0, 3.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        int ldq = 2;
        int indxq[2] = {1, 2};
        double rho = 1.0;
        int cutpnt = 1;
        double work[24] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                           0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        double dense[4] = {2.0, 1.0, 1.0, 4.0};

        dlaed1_(&n, d, q, &ldq, indxq, &rho, &cutpnt, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed1 info");
        ASSERT_EQ_DBL(d[0], 3.0 - sqrt(2.0), 1.0e-12, "dlaed1 smallest eigenvalue");
        ASSERT_EQ_DBL(d[1], 3.0 + sqrt(2.0), 1.0e-12, "dlaed1 largest eigenvalue");
        ASSERT_EQ_INT(indxq[0], 1, "dlaed1 first permutation entry");
        ASSERT_EQ_INT(indxq[1], 2, "dlaed1 second permutation entry");
        fb_assert_orthonormal_slaed1_d(q, ldq, 1.0e-12, "dlaed1 orthonormal vectors");
        fb_assert_eigenpairs_slaed1_d(dense, q, ldq, d, 1.0e-12, "dlaed1 eigenpair residual");
    }

    TEST_CASE("Accumulates the merged eigenvectors through the input basis");
    {
        int n = 2;
        double d[2] = {1.0, 3.0};
        double d_input[2] = {1.0, 3.0};
        double q[4] = {1.0, 0.0, 0.0, -1.0};
        double q_input[4] = {1.0, 0.0, 0.0, -1.0};
        int ldq = 2;
        int indxq[2] = {1, 2};
        double rho = 1.0;
        int cutpnt = 1;
        double work[24] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                           0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int iwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        int info = 0;
        double dense[4];

        fb_build_dense_slaed1_d(q_input, ldq, d_input, rho, cutpnt, dense);

        dlaed1_(&n, d, q, &ldq, indxq, &rho, &cutpnt, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dlaed1 accumulated basis info");
        fb_assert_orthonormal_slaed1_d(q, ldq, 1.0e-12, "dlaed1 accumulated vectors orthonormal");
        fb_assert_eigenpairs_slaed1_d(dense, q, ldq, d, 1.0e-12, "dlaed1 accumulated eigenpair residual");
    }
}

int main(void) {
    srand(42);
    test_dlaed1_basic();
    print_test_summary("dlaed1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
