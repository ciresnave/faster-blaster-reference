/* Deterministic tests for dspev_. */
#include "../test_common.h"

#include <math.h>

extern void dspev_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *info);

static void assert_dspev_eigenpairs(const double *w, const double *z, int ldz) {
    const double expected_low = 1.3819660112501051;
    const double expected_high = 3.6180339887498949;
    const double tol = 1.0E-12;
    double dot = (z[0] * z[ldz]) + (z[1] * z[ldz + 1]);
    double norm0 = (z[0] * z[0]) + (z[1] * z[1]);
    double norm1 = (z[ldz] * z[ldz]) + (z[ldz + 1] * z[ldz + 1]);
    double r0_low = ((2.0 * z[0]) + z[1]) - (w[0] * z[0]);
    double r1_low = (z[0] + (3.0 * z[1])) - (w[0] * z[1]);
    double r0_high = ((2.0 * z[ldz]) + z[ldz + 1]) - (w[1] * z[ldz]);
    double r1_high = (z[ldz] + (3.0 * z[ldz + 1])) - (w[1] * z[ldz + 1]);

    ASSERT_EQ_DBL(w[0], expected_low, tol, "dspev_ sorts the lower eigenvalue first");
    ASSERT_EQ_DBL(w[1], expected_high, tol, "dspev_ sorts the upper eigenvalue second");
    ASSERT_EQ_DBL(norm0, 1.0, tol, "dspev_ normalizes the first eigenvector");
    ASSERT_EQ_DBL(norm1, 1.0, tol, "dspev_ normalizes the second eigenvector");
    ASSERT_TRUE(fabs(dot) <= tol, "dspev_ returns orthogonal eigenvectors");
    ASSERT_TRUE(fabs(r0_low) <= tol && fabs(r1_low) <= tol, "dspev_ satisfies A*v=lambda*v for the first eigenpair");
    ASSERT_TRUE(fabs(r0_high) <= tol && fabs(r1_high) <= tol, "dspev_ satisfies A*v=lambda*v for the second eigenpair");
}

static void test_dspev_basic(void) {
    TEST_SUITE("dspev_ basic");

    TEST_CASE("Computes eigenvalues and eigenvectors for a 2x2 lower-packed matrix");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int ldz = 2;
        int info = -1;
        double ap[3] = {2.0, 1.0, 3.0};
        double w[2] = {0.0, 0.0};
        double z[4] = {0.0, 0.0, 0.0, 0.0};
        double work[16] = {0.0};

        dspev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &info);

        ASSERT_EQ_INT(info, 0, "dspev_ returns success");
        assert_dspev_eigenpairs(w, z, ldz);
    }

    TEST_CASE("Rejects a short leading dimension when eigenvectors are requested");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int ldz = 1;
        int info = 0;
        double ap[3] = {2.0, 1.0, 3.0};
        double w[2] = {123.0, 5.0};
        double z[2] = {7.0, -1.0};
        double work[16] = {0.0};

        dspev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &info);

        ASSERT_EQ_INT(info, -7, "dspev_ reports an invalid leading dimension for Z");
        ASSERT_EQ_DBL(w[0], 123.0, 0.0, "dspev_ leaves W[0] unchanged on error");
        ASSERT_EQ_DBL(w[1], 5.0, 0.0, "dspev_ leaves W[1] unchanged on error");
        ASSERT_EQ_DBL(z[0], 7.0, 0.0, "dspev_ leaves Z[0] unchanged on error");
        ASSERT_EQ_DBL(z[1], -1.0, 0.0, "dspev_ leaves Z[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_dspev_basic();
    print_test_summary("dspev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
