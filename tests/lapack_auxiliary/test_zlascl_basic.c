/* Test for zlascl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlascl_(char *type, int *kl, int *ku, double _Complex *cfrom, double _Complex *cto, int *m, int *n, double _Complex *a, int *lda, int *info);

static void test_zlascl_basic(void) {
    TEST_SUITE("zlascl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char type = 'N';
    int kl = 0;
    int ku = 0;
    double _Complex cfrom[1] = {0.0};
    double _Complex cto[1] = {0.0};
    int m = 0;
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    int info = 0;
        zlascl_(&type, &kl, &ku, cfrom, cto, &m, &n, a, &lda, &info);
    ASSERT_TRUE(info == 0, "zlascl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlascl_basic();
    print_test_summary("zlascl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
