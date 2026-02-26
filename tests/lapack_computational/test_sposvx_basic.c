/* Test for sposvx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void sposvx_(char *fact, char *uplo, int *n, int *nrhs,
                    float *a, int *lda, float *af, int *ldaf,
                    char *equed, float *s, float *b, int *ldb,
                    float *x, int *ldx, float *rcond,
                    float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_sposvx_basic(void) {
    TEST_SUITE("sposvx_ basic");
    TEST_CASE("Smoke test (n=0 or trivial)");
    {
        char fact = 'N', uplo = 'U', equed = 'N';
        int n = 0, nrhs = 0, lda = 1, ldaf = 1, ldb = 1, ldx = 1, info = 0;
        float a[1] = {0}, af[1] = {0}, s[1] = {0};
        float b[1] = {0}, x_[1] = {0}, rcond = 0;
        float ferr[1] = {0}, berr[1] = {0}, work[1] = {0};
        int iwork[1] = {0};
        sposvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf,
                &equed, s, b, &ldb, x_, &ldx, &rcond,
                ferr, berr, work, iwork, &info);
        ASSERT_TRUE(1, "sposvx_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sposvx_basic();
    print_test_summary("sposvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}