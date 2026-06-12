/* Sanity coverage for packed real symmetric eigenvalue drivers. */
#include "../test_common.h"

extern void sspev_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);
extern void dspevd_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work,
                    int *lwork, int *iwork, int *liwork, int *info);

static void test_packed_eigenvalue_ref_basic(void) {
    TEST_SUITE("packed real symmetric eigenvalue drivers");

    TEST_CASE("sspev_ returns sorted eigenvalues for a 2x2 lower-packed system");
    {
        char jobz = 'N';
        char uplo = 'L';
        int n = 2;
        int ldz = 1;
        int info = -1;
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float w[2] = {0.0F, 0.0F};
        float z[1] = {0.0F};
        float work[16] = {0.0F};

        sspev_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &info);

        ASSERT_EQ_INT(info, 0, "sspev_ returned 0");
        ASSERT_EQ_FLT(w[0], 1.3819660F, 1.0E-4F, "sspev_ lower eigenvalue");
        ASSERT_EQ_FLT(w[1], 3.6180341F, 1.0E-4F, "sspev_ upper eigenvalue");
    }

    TEST_CASE("dspevd_ workspace query and solve succeed for a 2x2 lower-packed system");
    {
        char jobz = 'N';
        char uplo = 'L';
        int n = 2;
        int ldz = 1;
        int lwork = -1;
        int liwork = -1;
        int info = -1;
        double ap_query[3] = {2.0, 1.0, 3.0};
        double ap[3] = {2.0, 1.0, 3.0};
        double w[2] = {0.0, 0.0};
        double z[1] = {0.0};
        double work_query[1] = {0.0};
        int iwork_query[1] = {0};
        double work[8] = {0.0};
        int iwork[1] = {0};

        dspevd_(&jobz, &uplo, &n, ap_query, w, z, &ldz, work_query, &lwork, iwork_query, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "dspevd_ workspace query returned 0");

        lwork = (int)work_query[0];
        liwork = iwork_query[0];
        ASSERT_TRUE(lwork <= 8, "dspevd_ query fits in the fixed sanity workspace");
        ASSERT_EQ_INT(liwork, 1, "dspevd_ query reports the expected integer workspace for eigenvalues only");

        dspevd_(&jobz, &uplo, &n, ap, w, z, &ldz, work, &lwork, iwork, &liwork, &info);

        ASSERT_EQ_INT(info, 0, "dspevd_ returned 0");
        ASSERT_EQ_DBL(w[0], 1.3819660112501051, 1.0E-12, "dspevd_ lower eigenvalue");
        ASSERT_EQ_DBL(w[1], 3.6180339887498949, 1.0E-12, "dspevd_ upper eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_packed_eigenvalue_ref_basic();
    print_test_summary("packed_eigenvalue_ref_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
