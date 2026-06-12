/* Test for dlag2s_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlag2s_(int *m, int *n, double *a, int *lda, float *sa, int *ldsa, int *info);

static void test_dlag2s_basic(void) {
    TEST_SUITE("dlag2s_ basic");

    TEST_CASE("converts a padded double matrix to single precision");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        int ldsa = 3;
        double a[6] = {1.25, 2.5, 99.0, -3.75, 4.125, 99.0};
        float sa[6] = {0.0F, 0.0F, 7.0F, 0.0F, 0.0F, 7.0F};
        int info = -1;

        dlag2s_(&m, &n, a, &lda, sa, &ldsa, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(sa[0], 1.25F, 0.0F, "col 0 row 0");
        ASSERT_EQ_FLT(sa[1], 2.5F, 0.0F, "col 0 row 1");
        ASSERT_EQ_FLT(sa[3], -3.75F, 0.0F, "col 1 row 0");
        ASSERT_EQ_FLT(sa[4], 4.125F, 0.0F, "col 1 row 1");
        ASSERT_EQ_FLT(sa[2], 7.0F, 0.0F, "guard 0");
        ASSERT_EQ_FLT(sa[5], 7.0F, 0.0F, "guard 1");
    }

    TEST_CASE("null matrix pointers report current error code");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldsa = 1;
        float sa[1] = {9.0F};
        int info = 0;

        dlag2s_(&m, &n, NULL, &lda, sa, &ldsa, &info);
        ASSERT_EQ_INT(info, -1, "null input matrix");

        info = 0;
        dlag2s_(&m, &n, (double[]){1.0}, &lda, NULL, &ldsa, &info);
        ASSERT_EQ_INT(info, -1, "null output matrix");
    }
}

int main(void) {
    srand(42);
    test_dlag2s_basic();
    print_test_summary("dlag2s_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
