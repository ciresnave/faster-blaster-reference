/* Test for dlahb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlahb_(int *n, int *nb, double *a, int *lda, double *tau, double *t, int *ldt, double *work, int *info);

static void test_dlahb_basic(void) {
    TEST_SUITE("dlahb_ basic");

    TEST_CASE("accepts valid dimensions");
    {
        int n = 3;
        int nb = 2;
        int lda = 3;
        int ldt = 2;
        double a[9] = {0.0};
        double tau[3] = {0.0};
        double t[4] = {0.0};
        double work[3] = {0.0};
        int info = -1;

        dlahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, 0, "valid info");
    }

    TEST_CASE("reports invalid argument positions");
    {
        int n = -1;
        int nb = 0;
        int lda = 1;
        int ldt = 1;
        double a[1] = {0.0};
        double tau[1] = {0.0};
        double t[1] = {0.0};
        double work[1] = {0.0};
        int info = 0;

        dlahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, -1, "negative n");

        n = 2;
        nb = 3;
        info = 0;
        dlahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, -2, "nb exceeds n");

        nb = 1;
        lda = 1;
        info = 0;
        dlahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, -4, "lda too small");

        lda = 2;
        ldt = 0;
        info = 0;
        dlahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, -7, "ldt too small");
    }
}

int main(void) {
    srand(42);
    test_dlahb_basic();
    print_test_summary("dlahb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
