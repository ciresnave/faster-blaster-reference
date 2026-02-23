/* Test for zlatps_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *ap, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info);

static void test_zlatps_basic(void) {
    TEST_SUITE("zlatps_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    char normin = 'N';
    int n = 0;
    double _Complex ap[1] = {0.0};
    double _Complex x[1] = {0.0};
    double _Complex scale[1] = {0.0};
    double _Complex cnorm[1] = {0.0};
    int info = 0;
        zlatps_(&uplo, &trans, &diag, &normin, &n, ap, x, scale, cnorm, &info);
    ASSERT_TRUE(info == 0, "zlatps_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlatps_basic();
    print_test_summary("zlatps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
