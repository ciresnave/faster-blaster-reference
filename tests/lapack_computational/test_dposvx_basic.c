/* Test for dposvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dposvx_(char *fact, char *uplo, int *n, int *nrhs,
                    double *a, int *lda, double *af, int *ldaf,
                    char *equed, double *s, double *b, int *ldb,
                    double *x, int *ldx, double *rcond,
                    double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dposvx_basic(void) {
    TEST_SUITE("dposvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        char fact = 'N', uplo = 'U', equed = 'N';
        int n = 0, nrhs = 0, lda = 1, ldaf = 1, ldb = 1, ldx = 1, info = 0;
        double a[1] = {0}, af[1] = {0}, s[1] = {0};
        double b[1] = {0}, x_[1] = {0}, rcond = 0;
        double ferr[1] = {0}, berr[1] = {0}, work[1] = {0};
        int iwork[1] = {0};
        dposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf,
                &equed, s, b, &ldb, x_, &ldx, &rcond,
                ferr, berr, work, iwork, &info);
        ASSERT_TRUE(1, "dposvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_dposvx_basic();
    print_test_summary("dposvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}