/* Test for clatps_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info);

static void test_clatps_basic(void) {
    TEST_SUITE("clatps_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    float _Complex ap[1] = {0.0f};
    float _Complex x[1] = {0.0f};
    float _Complex scale[1] = {0.0f};
    float _Complex cnorm[1] = {0.0f};
    int info = 0;
        clatps_(&uplo, &trans, &diag, &normin, &n, ap, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "clatps_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clatps_basic();
    print_test_summary("clatps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
