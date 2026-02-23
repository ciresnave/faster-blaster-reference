/* Test for clascl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clascl_(char *type, int *kl, int *ku, float _Complex *cfrom, float _Complex *cto, int *m, int *n, float _Complex *a, int *lda, int *info);

static void test_clascl_basic(void) {
    TEST_SUITE("clascl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char type = 'N';
    int kl = 0;
    int ku = 0;
    float _Complex cfrom[1] = {0.0f};
    float _Complex cto[1] = {0.0f};
    int m = 0;
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    int info = 0;
        clascl_(&type, &kl, &ku, cfrom, cto, &m, &n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "clascl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clascl_basic();
    print_test_summary("clascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
