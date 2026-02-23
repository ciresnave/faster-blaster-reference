/* Test for dlatbs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double *ab, int *ldab, double *x, double *scale, double *cnorm, int *info);

static void test_dlatbs_basic(void) {
    TEST_SUITE("dlatbs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    int kd = 0;
    double ab[1] = {0.0};
    int ldab = 0;
    double x[1] = {0.0};
    double scale[1] = {0.0};
    double cnorm[1] = {0.0};
    int info = 0;
        dlatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "dlatbs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlatbs_basic();
    print_test_summary("dlatbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
