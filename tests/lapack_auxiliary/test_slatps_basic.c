/* Test for slatps_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float *ap, float *x, float *scale, float *cnorm, int *info);

static void test_slatps_basic(void) {
    TEST_SUITE("slatps_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    float ap[1] = {0.0f};
    float x[1] = {0.0f};
    float scale[1] = {0.0f};
    float cnorm[1] = {0.0f};
    int info = 0;
        slatps_(&uplo, &trans, &diag, &normin, &n, ap, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "slatps_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slatps_basic();
    print_test_summary("slatps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
