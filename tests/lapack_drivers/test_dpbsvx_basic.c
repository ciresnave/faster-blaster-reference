/* Test for dpbsvx_ */
/* Expert banded positive definite solver (real double) */
#include "../test_common.h"
#include <stdio.h>

extern void dpbsvx_(char* fact, char* uplo, int* n, int* kd, int* nrhs, double* ab, int* ldab, double* afb, int* ldafb, char* equed, double* s, double* b, int* ldb, double* x, int* ldx, double* rcond, double* ferr, double* berr, double* work, int* iwork, int* info);

static void test_dpbsvx_basic(void) {
    TEST_SUITE("dpbsvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    double ab[1] = {0.0};
    int ldab = 1;
    double afb[1] = {0.0};
    int ldafb = 1;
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

        dpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, &iwork, &info);
        ASSERT_TRUE(info == 0, "dpbsvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_dpbsvx_basic();
    print_test_summary("dpbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
