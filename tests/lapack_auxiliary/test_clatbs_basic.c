/* Test for clatbs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float _Complex *ab, int *ldab, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info);

static void test_clatbs_basic(void) {
    TEST_SUITE("clatbs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    int kd = 0;
    float _Complex ab[1] = {0.0f};
    int ldab = 0;
    float _Complex x[1] = {0.0f};
    float _Complex scale[1] = {0.0f};
    float _Complex cnorm[1] = {0.0f};
    int info = 0;
        clatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "clatbs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clatbs_basic();
    print_test_summary("clatbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
