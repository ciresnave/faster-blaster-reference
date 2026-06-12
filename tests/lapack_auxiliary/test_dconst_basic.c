/* Test for dconst_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dconst_(int *n, double *val, double *a, int *lda);

static void test_dconst_basic(void) {
    TEST_SUITE("dconst_ basic");

    TEST_CASE("fills an n-by-n matrix with the requested constant");
    {
        int n = 2;
        int lda = 3;
        double val = -2.5;
        double a[6] = {9.0, 9.0, 7.0, 9.0, 9.0, 7.0};

        dconst_(&n, &val, a, &lda);

        ASSERT_EQ_DBL(a[0], -2.5, 0.0, "a(0,0)");
        ASSERT_EQ_DBL(a[1], -2.5, 0.0, "a(1,0)");
        ASSERT_EQ_DBL(a[3], -2.5, 0.0, "a(0,1)");
        ASSERT_EQ_DBL(a[4], -2.5, 0.0, "a(1,1)");
        ASSERT_EQ_DBL(a[2], 7.0, 0.0, "guard row column 0");
        ASSERT_EQ_DBL(a[5], 7.0, 0.0, "guard row column 1");
    }

    TEST_CASE("zero dimension leaves the buffer unchanged");
    {
        int n = 0;
        int lda = 1;
        double val = 3.0;
        double a[1] = {8.0};

        dconst_(&n, &val, a, &lda);

        ASSERT_EQ_DBL(a[0], 8.0, 0.0, "quick return preserves buffer");
    }

    TEST_CASE("negative dimension leaves the buffer unchanged");
    {
        int n = -2;
        int lda = 2;
        double val = -9.0;
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dconst_(&n, &val, a, &lda);

        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "negative n preserves a[0]");
        ASSERT_EQ_DBL(a[1], 2.0, 0.0, "negative n preserves a[1]");
        ASSERT_EQ_DBL(a[2], 3.0, 0.0, "negative n preserves a[2]");
        ASSERT_EQ_DBL(a[3], 4.0, 0.0, "negative n preserves a[3]");
    }
}

int main(void) {
    srand(42);
    test_dconst_basic();
    print_test_summary("dconst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
