/* Test for zposvx_ */
/* Expert positive definite solver (complex double) */
#include "../test_common.h"
#include <stdio.h>

extern void zposvx_(char* fact, char* uplo, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* af, int* ldaf, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);

static void test_zposvx_basic(void) {
    TEST_SUITE("zposvx_ basic");
    TEST_CASE("Basic callability test");
    {
    char fact = 'N';
    char uplo = 'U';
    int n = 1;
    int nrhs = 1;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex af[1] = {0.0};
    int ldaf = 1;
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

        zposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &equed, s, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, &info);
        ASSERT_TRUE(info == 0, "zposvx_ returned info==0");
    }
}

int main(void) {
    srand(42);
    test_zposvx_basic();
    print_test_summary("zposvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
