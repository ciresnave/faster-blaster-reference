/* Test for slahb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slahb_(int *n, int *nb, float *a, int *lda, float *tau, float *t, int *ldt, float *work, int *info);

static void test_slahb_basic(void) {
    TEST_SUITE("slahb_ basic");

    TEST_CASE("accepts valid dimensions");
    {
        int n = 3;
        int nb = 2;
        int lda = 3;
        int ldt = 2;
        float a[9] = {0.0F};
        float tau[3] = {0.0F};
        float t[4] = {0.0F};
        float work[3] = {0.0F};
        int info = -1;

        slahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, 0, "valid info");
    }

    TEST_CASE("reports invalid argument positions");
    {
        int n = -1;
        int nb = 0;
        int lda = 1;
        int ldt = 1;
        float a[1] = {0.0F};
        float tau[1] = {0.0F};
        float t[1] = {0.0F};
        float work[1] = {0.0F};
        int info = 0;

        slahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, -1, "negative n");

        n = 2;
        nb = 3;
        info = 0;
        slahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, -2, "nb exceeds n");

        nb = 1;
        lda = 1;
        info = 0;
        slahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, -4, "lda too small");

        lda = 2;
        ldt = 0;
        info = 0;
        slahb_(&n, &nb, a, &lda, tau, t, &ldt, work, &info);
        ASSERT_EQ_INT(info, -7, "ldt too small");
    }
}

int main(void) {
    srand(42);
    test_slahb_basic();
    print_test_summary("slahb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
