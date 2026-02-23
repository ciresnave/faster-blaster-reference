/* Test for dlatps_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double *ap, double *x, double *scale, double *cnorm, int *info);

static void test_dlatps_basic(void) {
    TEST_SUITE("dlatps_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    double ap[1] = {0.0};
    double x[1] = {0.0};
    double scale[1] = {0.0};
    double cnorm[1] = {0.0};
    int info = 0;
        dlatps_(&uplo, &trans, &diag, &normin, &n, ap, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "dlatps_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlatps_basic();
    print_test_summary("dlatps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
