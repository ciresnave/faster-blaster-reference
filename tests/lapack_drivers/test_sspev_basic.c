/* Deterministic tests for sspev_. */
#include "../test_common.h"

#include <math.h>

extern void sspev_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);

static void assert_sspev_eigenpairs(const float *w, const float *z, int ldz) {
    const float expected_low = 1.3819660F;
    const float expected_high = 3.6180341F;
    const float tol = 1.0E-4F;
    float dot = (z[0] * z[ldz]) + (z[1] * z[ldz + 1]);
    float norm0 = (z[0] * z[0]) + (z[1] * z[1]);
    float norm1 = (z[ldz] * z[ldz]) + (z[ldz + 1] * z[ldz + 1]);
    float r0_low = ((2.0F * z[0]) + z[1]) - (w[0] * z[0]);
    float r1_low = (z[0] + (3.0F * z[1])) - (w[0] * z[1]);
    float r0_high = ((2.0F * z[ldz]) + z[ldz + 1]) - (w[1] * z[ldz]);
    float r1_high = (z[ldz] + (3.0F * z[ldz + 1])) - (w[1] * z[ldz + 1]);

    ASSERT_EQ_FLT(w[0], expected_low, tol, "sspev_ sorts the lower eigenvalue first");
    ASSERT_EQ_FLT(w[1], expected_high, tol, "sspev_ sorts the upper eigenvalue second");
    ASSERT_EQ_FLT(norm0, 1.0F, tol, "sspev_ normalizes the first eigenvector");
    ASSERT_EQ_FLT(norm1, 1.0F, tol, "sspev_ normalizes the second eigenvector");
    ASSERT_TRUE(fabsf(dot) <= tol, "sspev_ returns orthogonal eigenvectors");
    ASSERT_TRUE(fabsf(r0_low) <= tol && fabsf(r1_low) <= tol, "sspev_ satisfies A*v=lambda*v for the first eigenpair");
    ASSERT_TRUE(fabsf(r0_high) <= tol && fabsf(r1_high) <= tol,
                "sspev_ satisfies A*v=lambda*v for the second eigenpair");
}

static void test_sspev_basic(void) {
    TEST_SUITE("sspev_ basic");

    TEST_CASE("Validates JOBZ before the zero-size quick return");
    {
        char jobz = 'X';
        char uplo = 'L';
        int n = 0;
        int ldz = 1;
        int info = 0;
        float ap[1] = {0.0F};
        float w[1] = {123.0F};
        float z[1] = {5.0F};
        float work[1] = {0.0F};

        sspev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &info);

        ASSERT_EQ_INT(info, -1, "sspev_ rejects an invalid JOBZ even when n is zero");
        ASSERT_EQ_FLT(w[0], 123.0F, 0.0F, "sspev_ leaves W unchanged on validation failure");
        ASSERT_EQ_FLT(z[0], 5.0F, 0.0F, "sspev_ leaves Z unchanged on validation failure");
    }

    TEST_CASE("Computes eigenvalues and eigenvectors for a 2x2 lower-packed matrix");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int ldz = 2;
        int info = -1;
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float w[2] = {0.0F, 0.0F};
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work[16] = {0.0F};

        sspev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &info);

        ASSERT_EQ_INT(info, 0, "sspev_ returns success");
        assert_sspev_eigenpairs(w, z, ldz);
    }
}

int main(void) {
    srand(42);
    test_sspev_basic();
    print_test_summary("sspev_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
