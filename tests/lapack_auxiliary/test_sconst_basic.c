/* Test for sconst_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void sconst_(int *n, float *val, float *a, int *lda);

static void test_sconst_basic(void) {
    TEST_SUITE("sconst_ basic");

    TEST_CASE("fills an n-by-n matrix with the requested constant");
    {
        int n = 2;
        int lda = 3;
        float val = -2.5F;
        float a[6] = {9.0F, 9.0F, 7.0F, 9.0F, 9.0F, 7.0F};

        sconst_(&n, &val, a, &lda);

        ASSERT_EQ_FLT(a[0], -2.5F, 0.0F, "a(0,0)");
        ASSERT_EQ_FLT(a[1], -2.5F, 0.0F, "a(1,0)");
        ASSERT_EQ_FLT(a[3], -2.5F, 0.0F, "a(0,1)");
        ASSERT_EQ_FLT(a[4], -2.5F, 0.0F, "a(1,1)");
        ASSERT_EQ_FLT(a[2], 7.0F, 0.0F, "guard row column 0");
        ASSERT_EQ_FLT(a[5], 7.0F, 0.0F, "guard row column 1");
    }

    TEST_CASE("zero dimension leaves the buffer unchanged");
    {
        int n = 0;
        int lda = 1;
        float val = 3.0F;
        float a[1] = {8.0F};

        sconst_(&n, &val, a, &lda);

        ASSERT_EQ_FLT(a[0], 8.0F, 0.0F, "quick return preserves buffer");
    }

    TEST_CASE("negative dimension also leaves the buffer unchanged");
    {
        int n = -3;
        int lda = 2;
        float val = -9.0F;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        sconst_(&n, &val, a, &lda);

        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "negative n preserves a[0]");
        ASSERT_EQ_FLT(a[1], 2.0F, 0.0F, "negative n preserves a[1]");
        ASSERT_EQ_FLT(a[2], 3.0F, 0.0F, "negative n preserves a[2]");
        ASSERT_EQ_FLT(a[3], 4.0F, 0.0F, "negative n preserves a[3]");
    }
}

int main(void) {
    srand(42);
    test_sconst_basic();
    print_test_summary("sconst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
