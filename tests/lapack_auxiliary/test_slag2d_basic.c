/* Test for slag2d_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slag2d_(int *m, int *n, float *sa, int *ldsa, double *a, int *lda, int *info);

static void test_slag2d_basic(void) {
    TEST_SUITE("slag2d_ basic");

    TEST_CASE("converts a padded single precision matrix to double precision");
    {
        int m = 2;
        int n = 2;
        int ldsa = 3;
        int lda = 3;
        float sa[6] = {1.25F, 2.5F, 99.0F, -3.75F, 4.125F, 99.0F};
        double a[6] = {0.0, 0.0, 7.0, 0.0, 0.0, 7.0};
        int info = -1;

        slag2d_(&m, &n, sa, &ldsa, a, &lda, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(a[0], 1.25, 0.0, "col 0 row 0");
        ASSERT_EQ_DBL(a[1], 2.5, 0.0, "col 0 row 1");
        ASSERT_EQ_DBL(a[3], -3.75, 0.0, "col 1 row 0");
        ASSERT_EQ_DBL(a[4], 4.125, 0.0, "col 1 row 1");
        ASSERT_EQ_DBL(a[2], 7.0, 0.0, "guard 0");
        ASSERT_EQ_DBL(a[5], 7.0, 0.0, "guard 1");
    }

    TEST_CASE("null matrix pointers report current error code");
    {
        int m = 1;
        int n = 1;
        int ldsa = 1;
        int lda = 1;
        double a[1] = {9.0};
        int info = 0;

        slag2d_(&m, &n, NULL, &ldsa, a, &lda, &info);
        ASSERT_EQ_INT(info, -1, "null input matrix");

        info = 0;
        slag2d_(&m, &n, (float[]){1.0F}, &ldsa, NULL, &lda, &info);
        ASSERT_EQ_INT(info, -1, "null output matrix");
    }
}

int main(void) {
    srand(42);
    test_slag2d_basic();
    print_test_summary("slag2d_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
