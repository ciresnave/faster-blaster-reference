/* Deterministic tests for sspevx_. */
#include "../test_common.h"

#include <math.h>

extern void sspevx_(char *jobz, char *range, char *uplo, int *n, float *ap, float *vl, float *vu, int *il, int *iu,
                    float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail,
                    int *info);

static void assert_sspevx_largest_eigenpair(float eigenvalue, const float *z) {
    const float expected_high = 3.6180341F;
    const float tol = 1.0E-4F;
    float norm = (z[0] * z[0]) + (z[1] * z[1]);
    float r0 = ((2.0F * z[0]) + z[1]) - (eigenvalue * z[0]);
    float r1 = (z[0] + (3.0F * z[1])) - (eigenvalue * z[1]);

    ASSERT_EQ_FLT(eigenvalue, expected_high, tol, "sspevx_ selects the larger eigenvalue");
    ASSERT_EQ_FLT(norm, 1.0F, tol, "sspevx_ normalizes the selected eigenvector");
    ASSERT_TRUE(fabsf(r0) <= tol && fabsf(r1) <= tol, "sspevx_ satisfies A*v=lambda*v for the selected eigenpair");
}

static void test_sspevx_basic(void) {
    TEST_SUITE("sspevx_ basic");

    TEST_CASE("Selects the largest eigenpair by index");
    {
        char jobz = 'V';
        char range = 'I';
        char uplo = 'L';
        int n = 2;
        int il = 2;
        int iu = 2;
        int ldz = 2;
        int m = 0;
        int info = -1;
        float vl = 0.0F;
        float vu = 0.0F;
        float abstol = 0.0F;
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float w[2] = {0.0F, 0.0F};
        float z[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work[32] = {0.0F};
        int iwork[32] = {0};
        int ifail[2] = {-1, -1};

        sspevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork, ifail, &info);

        ASSERT_EQ_INT(info, 0, "sspevx_ returns success");
        ASSERT_EQ_INT(m, 1, "sspevx_ returns one selected eigenpair");
        assert_sspevx_largest_eigenpair(w[0], z);
    }

    TEST_CASE("Rejects an invalid index range");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'L';
        int n = 2;
        int il = 2;
        int iu = 1;
        int ldz = 1;
        int m = 77;
        int info = 0;
        float vl = 0.0F;
        float vu = 0.0F;
        float abstol = 0.0F;
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float w[2] = {123.0F, 5.0F};
        float z[1] = {7.0F};
        float work[32] = {0.0F};
        int iwork[32] = {0};
        int ifail[2] = {-1, -1};

        sspevx_(&jobz, &range, &uplo, &n, ap, &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz, work, iwork, ifail, &info);

        ASSERT_EQ_INT(info, -9, "sspevx_ reports an invalid upper index");
        ASSERT_EQ_INT(m, 77, "sspevx_ leaves M unchanged on validation failure");
        ASSERT_EQ_FLT(w[0], 123.0F, 0.0F, "sspevx_ leaves W[0] unchanged on error");
        ASSERT_EQ_FLT(w[1], 5.0F, 0.0F, "sspevx_ leaves W[1] unchanged on error");
    }
}

int main(void) {
    srand(42);
    test_sspevx_basic();
    print_test_summary("sspevx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
