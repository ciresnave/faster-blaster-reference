/* Test for dppsvx_ */
/* Expert packed positive definite solver (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dppsvx_(char* fact, char* uplo, int* n, int* nrhs, double* ap, double* afp, char* equed, double* s, double* b, int* ldb, double* x, int* ldx, double* rcond, double* ferr, double* berr, double* work, int* iwork, int* info);

static void test_dppsvx_basic(void) {
    TEST_SUITE("dppsvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int nrhs = 1;
    double ap[1] = {0.0};
    double afp[1] = {0.0};
    char equed = 'N';
    double s[1] = {0.0};
    double b[1] = {0.0};
    int ldb = 1;
    double x[1] = {0.0};
    int ldx = 0;
    double rcond[1] = {0.0};
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;

        dppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, &iwork, &info);
        ASSERT_TRUE(info == 0, "dppsvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dppsvx_basic();
    print_test_summary("dppsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
