/* Deterministic tests for dspevx_. */
#include "../test_common.h"

#include <math.h>

extern void dspevx_(char *jobz, char *range, char *uplo, int *n, double *ap, double *vl, double *vu, int *il, int *iu,
                    double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail,
                    int *info);

static void assert_dspevx_largest_eigenpair(double eigenvalue, const double *z) {
    const double expected_high = 3.6180339887498949;
    const double tol = 1.0E-12;
    double norm = (z[0] * z[0]) + (z[1] * z[1]);
    double r0 = ((2.0 * z[0]) + z[1]) - (eigenvalue * z[0]);
    double r1 = (z[0] + (3.0 * z[1])) - (eigenvalue * z[1]);

    ASSERT_EQ_DBL(eigenvalue, expected_high, tol, "dspevx_ selects the larger eigenvalue");
    ASSERT_EQ_DBL(norm, 1.0, tol, "dspevx_ normalizes the selected eigenvector");
    ASSERT_TRUE(fabs(r0) <= tol && fabs(r1) <= tol, "dspevx_ satisfies A*v=lambda*v for the selected eigenpair");
}

static void test_dspevx_basic(void) {
    TEST_SUITE("dspevx_ basic");

    TEST_CASE("Selects the largest eigenpair by value range");
    {
        char jobz = 'V';
        char range = 'V';
        char uplo = 'L';
        int n = 2;
        int il = 0;
        int iu = 0;
        int ldz = 2;
        int m = 0;
        int info = -1;
        double vl = 2.5;
        double vu = 4.0;
        double abstol = 0.0;
        double ap[3] = {2.0, 1.0, 3.0};
        double w[2] = {0.0, 0.0};
        double z[4] = {0.0, 0.0, 0.0, 0.0};
        double work[32] = {0.0};
        int iwork[32] = {0};
        int ifail[2] = {-1, -1};

        dspevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork, ifail, &info);

        ASSERT_EQ_INT(info, 0, "dspevx_ returns success");
        ASSERT_EQ_INT(m, 1, "dspevx_ returns one selected eigenpair");
        assert_dspevx_largest_eigenpair(w[0], z);
    }

    TEST_CASE("Rejects a short leading dimension when eigenvectors are requested");
    {
        char jobz = 'V';
        char range = 'I';
        char uplo = 'L';
        int n = 2;
        int il = 1;
        int iu = 2;
        int ldz = 1;
        int m = 77;
        int info = 0;
        double vl = 0.0;
        double vu = 0.0;
        double abstol = 0.0;
        double ap[3] = {2.0, 1.0, 3.0};
        double w[2] = {123.0, 5.0};
        double z[2] = {7.0, -1.0};
        double work[32] = {0.0};
        int iwork[32] = {0};
        int ifail[2] = {-1, -1};

        dspevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork, ifail, &info);

        ASSERT_EQ_INT(info, -14, "dspevx_ reports an invalid leading dimension for Z");
        ASSERT_EQ_INT(m, 77, "dspevx_ leaves M unchanged on validation failure");
        ASSERT_EQ_DBL(w[0], 123.0, 0.0, "dspevx_ leaves W[0] unchanged on error");
        ASSERT_EQ_DBL(w[1], 5.0, 0.0, "dspevx_ leaves W[1] unchanged on error");
        ASSERT_EQ_DBL(z[0], 7.0, 0.0, "dspevx_ leaves Z[0] unchanged on error");
        ASSERT_EQ_DBL(z[1], -1.0, 0.0, "dspevx_ leaves Z[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_dspevx_basic();
    print_test_summary("dspevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
