/* Sanity coverage for packed real symmetric expert drivers. */
#include "../test_common.h"

extern void sspsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb,
                    float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
extern void dspsvx_(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb,
                    double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork,
                    int *info);

static void test_spsv_ref_basic(void) {
    TEST_SUITE("packed real symmetric expert drivers");

    TEST_CASE("sspsvx_ solves a representative lower-packed system");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float ap[3] = {4.0F, 1.0F, 3.0F};
        float afp[3] = {0.0F, 0.0F, 0.0F};
        float b[2] = {6.0F, 7.0F};
        float x[2] = {0.0F, 0.0F};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int iwork[2] = {0, 0};

        sspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "sspsvx_ returned 0");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "sspsvx_ solution[0]");
        ASSERT_EQ_FLT(x[1], 2.0F, 1.0e-5F, "sspsvx_ solution[1]");
    }

    TEST_CASE("dspsvx_ solves a representative lower-packed system");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double ap[3] = {4.0, 1.0, 3.0};
        double afp[3] = {0.0, 0.0, 0.0};
        double b[2] = {6.0, 7.0};
        double x[2] = {0.0, 0.0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int iwork[2] = {0, 0};

        dspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dspsvx_ returned 0");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dspsvx_ solution[0]");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dspsvx_ solution[1]");
    }
}

int main(void) {
    srand(42);
    test_spsv_ref_basic();
    print_test_summary("spsv_ref_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
