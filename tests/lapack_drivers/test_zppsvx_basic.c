/* Test for zppsvx_ */
/* Expert packed positive definite solver (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zppsvx_(char* fact, char* uplo, int* n, int* nrhs, double _Complex* ap, double _Complex* afp, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);

static void test_zppsvx_basic(void) {
    TEST_SUITE("zppsvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int nrhs = 1;
    double _Complex ap[1] = {0.0};
    double _Complex afp[1] = {0.0};
    char equed = 'N';
    double s[1] = {0.0};
    double _Complex b[1] = {0.0};
    int ldb = 1;
    double _Complex x[1] = {0.0};
    int ldx = 0;
    double rcond[1] = {0.0};
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double _Complex work[1] = {0.0};
    double rwork[1] = {0.0};
    int info = 0;

        zppsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, &info);
        ASSERT_TRUE(info == 0, "zppsvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zppsvx_basic();
    print_test_summary("zppsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
