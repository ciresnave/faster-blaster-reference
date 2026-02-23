/* Test for zpbsvx_ */
/* Expert banded positive definite solver (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zpbsvx_(char* fact, char* uplo, int* n, int* kd, int* nrhs, double _Complex* ab, int* ldab, double _Complex* afb, int* ldafb, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);

static void test_zpbsvx_basic(void) {
    TEST_SUITE("zpbsvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int kd = 0;
    int nrhs = 1;
    double _Complex ab[1] = {0.0};
    int ldab = 1;
    double _Complex afb[1] = {0.0};
    int ldafb = 1;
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

        zpbsvx_(&fact, &uplo, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, &info);
        ASSERT_TRUE(info == 0, "zpbsvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zpbsvx_basic();
    print_test_summary("zpbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
