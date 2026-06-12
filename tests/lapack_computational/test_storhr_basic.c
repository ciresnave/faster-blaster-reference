/* Test for storhr_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void storhr_(int *m, int *n, float *a, int *lda, float *tau, float *d, float *s, float *c, float *work, int *info);

static void test_storhr_basic(void) {
    TEST_SUITE("storhr_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        int m = -1;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 1;
        float tau[1] = {2.0F};
        float d[1] = {3.0F};
        float s[1] = {4.0F};
        float c[1] = {5.0F};
        float work[1] = {6.0F};
        int info = 0;

        storhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);
        ASSERT_EQ_INT(-1, info, "storhr_ negative m info");

        m = 2;
        n = 3;
        info = 0;
        storhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);
        ASSERT_EQ_INT(-2, info, "storhr_ n greater than m info");

        n = 2;
        lda = 1;
        info = 0;
        storhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);
        ASSERT_EQ_INT(-4, info, "storhr_ short lda info");
    }

    TEST_CASE("zero-size input succeeds without touching outputs");
    {
        int m = 0;
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float tau[2] = {7.0F, 8.0F};
        float d[1] = {3.0F};
        float s[1] = {4.0F};
        float c[1] = {5.0F};
        float work[1] = {6.0F};
        int info = -1;

        storhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);
        ASSERT_EQ_INT(0, info, "storhr_ zero-size info");
        ASSERT_EQ_FLT(7.0F, tau[0], 0.0F, "storhr_ zero-size preserves tau[0]");
        ASSERT_EQ_FLT(8.0F, tau[1], 0.0F, "storhr_ zero-size preserves tau[1]");
    }

    TEST_CASE("valid input zeroes only the active tau prefix");
    {
        int m = 4;
        int n = 2;
        float a[16] = {0.0F};
        int lda = 4;
        float tau[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float d[2] = {5.0F, 6.0F};
        float s[2] = {7.0F, 8.0F};
        float c[2] = {9.0F, 10.0F};
        float work[2] = {11.0F, 12.0F};
        int info = -1;

        storhr_(&m, &n, a, &lda, tau, d, s, c, work, &info);

        ASSERT_EQ_INT(0, info, "storhr_ valid info");
        ASSERT_EQ_FLT(0.0F, tau[0], 0.0F, "storhr_ valid tau[0]");
        ASSERT_EQ_FLT(0.0F, tau[1], 0.0F, "storhr_ valid tau[1]");
        ASSERT_EQ_FLT(3.0F, tau[2], 0.0F, "storhr_ valid preserves tau[2]");
        ASSERT_EQ_FLT(4.0F, tau[3], 0.0F, "storhr_ valid preserves tau[3]");
        ASSERT_EQ_FLT(5.0F, d[0], 0.0F, "storhr_ valid preserves d");
        ASSERT_EQ_FLT(7.0F, s[0], 0.0F, "storhr_ valid preserves s");
        ASSERT_EQ_FLT(9.0F, c[0], 0.0F, "storhr_ valid preserves c");
        ASSERT_EQ_FLT(11.0F, work[0], 0.0F, "storhr_ valid preserves work");
    }
}

int main(void) {
    srand(42);
    test_storhr_basic();
    print_test_summary("storhr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
