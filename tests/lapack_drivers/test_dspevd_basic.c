/* Deterministic tests for dspevd_. */
#include "../test_common.h"

#include <math.h>

extern void dspevd_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work,
                    int *lwork, int *iwork, int *liwork, int *info);

static void assert_dspevd_eigenpairs(const double *w, const double *z, int ldz) {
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

    ASSERT_EQ_DBL(w[0], expected_low, tol, "dspevd_ sorts the lower eigenvalue first");
    ASSERT_EQ_DBL(w[1], expected_high, tol, "dspevd_ sorts the upper eigenvalue second");
    ASSERT_EQ_DBL(norm0, 1.0, tol, "dspevd_ normalizes the first eigenvector");
    ASSERT_EQ_DBL(norm1, 1.0, tol, "dspevd_ normalizes the second eigenvector");
    ASSERT_TRUE(fabs(dot) <= tol, "dspevd_ returns orthogonal eigenvectors");
    ASSERT_TRUE(fabs(r0_low) <= tol && fabs(r1_low) <= tol, "dspevd_ satisfies A*v=lambda*v for the first eigenpair");
    ASSERT_TRUE(fabs(r0_high) <= tol && fabs(r1_high) <= tol,
                "dspevd_ satisfies A*v=lambda*v for the second eigenpair");
}

static void test_dspevd_basic(void) {
    TEST_SUITE("dspevd_ basic");

    TEST_CASE("Reports workspace requirements through a query");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int ldz = 2;
        int lwork = -1;
        int liwork = -1;
        int info = -1;
        double ap[3] = {2.0, 1.0, 3.0};
        double w[2] = {0.0, 0.0};
        double z[4] = {0.0, 0.0, 0.0, 0.0};
        double work_query[1] = {0.0};
        int iwork_query[1] = {0};

        dspevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work_query, &lwork, iwork_query, &liwork, &info);

        ASSERT_EQ_INT(info, 0, "dspevd_ workspace query succeeds");
        ASSERT_TRUE((int)work_query[0] >= 17, "dspevd_ reports enough real workspace for a 2x2 eigenvector solve");
        ASSERT_TRUE(iwork_query[0] >= 13, "dspevd_ reports enough integer workspace for a 2x2 eigenvector solve");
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
        double ap_query[3] = {2.0, 1.0, 3.0};
        double ap[3] = {2.0, 1.0, 3.0};
        double w[2] = {0.0, 0.0};
        double z[4] = {0.0, 0.0, 0.0, 0.0};
        double work_query[1] = {0.0};
        int iwork_query[1] = {0};
        double work[32] = {0.0};
        int iwork[16] = {0};

        dspevd_(&jobz, &uplo, &n, ap_query, w, z, &ldz, work_query, &lwork_query, iwork_query, &liwork_query, &info);
        ASSERT_EQ_INT(info, 0, "dspevd_ workspace query succeeds before execution");

        lwork_query = (int)work_query[0];
        liwork_query = iwork_query[0];
        ASSERT_TRUE(lwork_query <= 32, "dspevd_ query fits in the fixed validation workspace");
        ASSERT_TRUE(liwork_query <= 16, "dspevd_ integer query fits in the fixed validation workspace");

        dspevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork_query, iwork, &liwork_query, &info);

        ASSERT_EQ_INT(info, 0, "dspevd_ returns success");
        assert_dspevd_eigenpairs(w, z, ldz);
    }

    TEST_CASE("Rejects insufficient integer workspace");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int ldz = 2;
        int lwork = 32;
        int liwork = 1;
        int info = 0;
        double ap[3] = {2.0, 1.0, 3.0};
        double w[2] = {123.0, 5.0};
        double z[4] = {7.0, -1.0, 8.0, 2.0};
        double work[32] = {0.0};
        int iwork[1] = {0};

        dspevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(info, -11, "dspevd_ reports insufficient integer workspace");
        ASSERT_EQ_DBL(w[0], 123.0, 0.0, "dspevd_ leaves W[0] unchanged on workspace failure");
        ASSERT_EQ_DBL(z[0], 7.0, 0.0, "dspevd_ leaves Z[0] unchanged on workspace failure");
    }
}

int main(void) {
    srand(42);
    test_dspevd_basic();
    print_test_summary("dspevd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
