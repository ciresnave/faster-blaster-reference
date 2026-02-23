/* Test for dbdsqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d, double *e, double *VT, const int *ldvt, double *U, const int *ldu, double *C, const int *ldc, double *work, int *info);

static void test_dbdsqr_basic(void) {
    TEST_SUITE("dbdsqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int ncvt = 0;
    int nru = 0;
    int ncc = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double VT[1] = {0.0};
    int ldvt = 1;
    double U[1] = {0.0};
    int ldu = 1;
    double C[1] = {0.0};
    int ldc = 1;
    double work[1] = {0.0};
    int info = 0;
        dbdsqr_(&uplo, &n, &ncvt, &nru, &ncc, d, e, VT, &ldvt, U, &ldu, C, &ldc, work, &info);
    ASSERT_TRUE(info == 0, "dbdsqr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dbdsqr_basic();
    print_test_summary("dbdsqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
