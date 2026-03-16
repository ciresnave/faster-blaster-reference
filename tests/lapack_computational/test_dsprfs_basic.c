/* Test for dsprfs_ - iterative refinement for symmetric packed system (double) */
#include "../test_common.h"
#include <stdlib.h>

extern void dsptrf_(char *uplo, int *n, double *ap, int *ipiv, int *info);
extern void dsprfs_(const char *uplo, const int *n, const int *nrhs, const double *ap, const double *afp,
                    const int *ipiv, const double *b, const int *ldb, double *x, const int *ldx, double *ferr,
                    double *berr, double *work, int *iwork, int *info);

static void test_dsprfs_input_validation(void) {
    TEST_SUITE("dsprfs_ input validation");
    TEST_CASE("n < 0 gives info < 0");
    {
        const char uplo = 'U';
        const int n = -1;
        const int nrhs = 1;
        const int ldb = 1;
        const int ldx = 1;
        int info = 0;
        double ap[1] = {1.0};
        double afp[1] = {1.0};
        int ipiv[1] = {1};
        double b[1] = {1.0};
        double x[1] = {1.0};
        double ferr[1];
        double berr[1];
        double work[4];
        int iwork[2];
        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_TRUE(info < 0, "dsprfs_: n=-1 gives info < 0");
    }
}

static void test_dsprfs_refine(void) {
    TEST_SUITE("dsprfs_ iterative refinement");
    TEST_CASE("Refine solution of [4,2;2,3]x=[6;5] -> berr near zero");
    {
        /* Packed upper: ap[0]=A00=4, ap[1]=A01=2, ap[2]=A11=3 */
        const char uplo = 'U';
        const int n = 2;
        const int nrhs = 1;
        const int ldb = 2;
        const int ldx = 2;
        int info = 0;
        double ap[3] = {4.0, 2.0, 3.0};
        double afp[3] = {4.0, 2.0, 3.0};
        int ipiv[2] = {0, 0};
        /* Factor afp with dsptrf_ */
        char uplo2 = 'U';
        int n2 = n;
        dsptrf_(&uplo2, &n2, afp, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "dsprfs_: factorization of packed matrix succeeds");
        /* Exact solution x=[1,1], b=[6,5] */
        double b[2] = {6.0, 5.0};
        double x[2] = {1.0, 1.0};
        double ferr[1];
        double berr[1];
        double work[8];
        int iwork[2];
        dsprfs_(&uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
        ASSERT_EQ_INT(info, 0, "dsprfs_: refinement returns info=0");
        ASSERT_TRUE(berr[0] < 1e-10, "dsprfs_: backward error near zero for exact solution");
    }
}

int main(void) {
    srand(42);
    test_dsprfs_input_validation();
    test_dsprfs_refine();
    print_test_summary("dsprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
