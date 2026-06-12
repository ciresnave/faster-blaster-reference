/* Deterministic tests for sspevd_. */
#include "../test_common.h"

#include <math.h>

extern void sspevd_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *lwork,
                    int *iwork, int *liwork, int *info);

static void assert_sspevd_eigenpairs(const float *w, const float *z, int ldz) {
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

    ASSERT_EQ_FLT(w[0], expected_low, tol, "sspevd_ sorts the lower eigenvalue first");
    ASSERT_EQ_FLT(w[1], expected_high, tol, "sspevd_ sorts the upper eigenvalue second");
    ASSERT_EQ_FLT(norm0, 1.0F, tol, "sspevd_ normalizes the first eigenvector");
    ASSERT_EQ_FLT(norm1, 1.0F, tol, "sspevd_ normalizes the second eigenvector");
    ASSERT_TRUE(fabsf(dot) <= tol, "sspevd_ returns orthogonal eigenvectors");
    ASSERT_TRUE(fabsf(r0_low) <= tol && fabsf(r1_low) <= tol, "sspevd_ satisfies A*v=lambda*v for the first eigenpair");
    ASSERT_TRUE(fabsf(r0_high) <= tol && fabsf(r1_high) <= tol,
                "sspevd_ satisfies A*v=lambda*v for the second eigenpair");
}

static void test_sspevd_basic(void) {
    TEST_SUITE("sspevd_ basic");

    TEST_CASE("Reports workspace requirements through a query");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int ldz = 2;
        int lwork = -1;
        int liwork = -1;
        int info = -1;
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float w[2] = {0.0F, 0.0F};
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work_query[1] = {0.0F};
        int iwork_query[1] = {0};

        sspevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work_query, &lwork, iwork_query, &liwork, &info);

        ASSERT_EQ_INT(info, 0, "sspevd_ workspace query succeeds");
        ASSERT_TRUE((int)work_query[0] >= 17, "sspevd_ reports enough real workspace for a 2x2 eigenvector solve");
        ASSERT_TRUE(iwork_query[0] >= 13, "sspevd_ reports enough integer workspace for a 2x2 eigenvector solve");
    }

    TEST_CASE("Computes eigenvalues and eigenvectors after a workspace query");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int ldz = 2;
        int lwork_query = -1;
        int liwork_query = -1;
        int info = -1;
        float ap_query[3] = {2.0F, 1.0F, 3.0F};
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float w[2] = {0.0F, 0.0F};
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work_query[1] = {0.0F};
        int iwork_query[1] = {0};
        float work[32] = {0.0F};
        int iwork[16] = {0};

        sspevd_(&jobz, &uplo, &n, ap_query, w, z, &ldz, work_query, &lwork_query, iwork_query, &liwork_query, &info);
        ASSERT_EQ_INT(info, 0, "sspevd_ workspace query succeeds before execution");

        lwork_query = (int)work_query[0];
        liwork_query = iwork_query[0];
        ASSERT_TRUE(lwork_query <= 32, "sspevd_ query fits in the fixed validation workspace");
        ASSERT_TRUE(liwork_query <= 16, "sspevd_ integer query fits in the fixed validation workspace");

        sspevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork_query, iwork, &liwork_query, &info);

        ASSERT_EQ_INT(info, 0, "sspevd_ returns success");
        assert_sspevd_eigenpairs(w, z, ldz);
    }

    TEST_CASE("Rejects insufficient real workspace");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int ldz = 2;
        int lwork = 1;
        int liwork = 1;
        int info = 0;
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float w[2] = {123.0F, 5.0F};
        float z[4] = {7.0F, -1.0F, 8.0F, 2.0F};
        float work[1] = {0.0F};
        int iwork[1] = {0};

        sspevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(info, -9, "sspevd_ reports insufficient real workspace");
        ASSERT_EQ_FLT(w[0], 123.0F, 0.0F, "sspevd_ leaves W[0] unchanged on workspace failure");
        ASSERT_EQ_FLT(z[0], 7.0F, 0.0F, "sspevd_ leaves Z[0] unchanged on workspace failure");
    }
}

int main(void) {
    srand(42);
    test_sspevd_basic();
    print_test_summary("sspevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
