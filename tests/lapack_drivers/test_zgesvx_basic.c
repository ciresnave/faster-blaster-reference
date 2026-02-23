/* Test for zgesvx_ */
/* Expert driver for complex general linear system (double) */
#include "../test_common.h"
#include <stdio.h>

extern void zgesvx_(char* fact, char* trans, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* af, int* ldaf, int* ipiv, char* equed, double* r, double* c, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);

static void test_zgesvx_basic(void) {
    TEST_SUITE("zgesvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char trans = 'N';
    int n = 1;
    int nrhs = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex af[1] = {0.0};
    int ldaf = 1;
    int ipiv = 0;
    char equed = 'N';
    double r[1] = {0.0};
    double c[1] = {0.0};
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

        zgesvx_(&fact, &trans, &n, &nrhs, a, &lda, af, &ldaf, &ipiv, &equed, r, c, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, &info);
        ASSERT_TRUE(info == 0, "zgesvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zgesvx_basic();
    print_test_summary("zgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
