/* Tests for slarp_ */
#include "../test_common.h"

extern void slarp_(int *j, float *v, int *incv, float *x, int *incx, float *c, float *s);

static void test_slarp_basic(void) {
    TEST_SUITE("slarp_ basic");

    TEST_CASE("applies the rotation across all j elements with strides");
    {
        int j = 3;
        int incv = 2;
        int incx = 2;
        float c = 0.6F;
        float s = 0.8F;
        float v[6] = {1.0F, 91.0F, -2.0F, 92.0F, 3.0F, 93.0F};
        float x[6] = {4.0F, 81.0F, 5.0F, 82.0F, -6.0F, 83.0F};

        slarp_(&j, v, &incv, x, &incx, &c, &s);

        ASSERT_EQ_FLT(x[0], 3.2F, 1.0e-6F, "x[0] rotated");
        ASSERT_EQ_FLT(v[0], -2.6F, 1.0e-6F, "v[0] rotated");
        ASSERT_EQ_FLT(x[2], 1.4F, 1.0e-6F, "x[2] rotated");
        ASSERT_EQ_FLT(v[2], -5.2F, 1.0e-6F, "v[2] rotated");
        ASSERT_EQ_FLT(x[4], -1.2F, 1.0e-6F, "x[4] rotated");
        ASSERT_EQ_FLT(v[4], 6.6F, 1.0e-6F, "v[4] rotated");
        ASSERT_EQ_FLT(v[1], 91.0F, 0.0F, "v padding unchanged");
        ASSERT_EQ_FLT(v[3], 92.0F, 0.0F, "v second padding unchanged");
        ASSERT_EQ_FLT(v[5], 93.0F, 0.0F, "v third padding unchanged");
        ASSERT_EQ_FLT(x[1], 81.0F, 0.0F, "x padding unchanged");
        ASSERT_EQ_FLT(x[3], 82.0F, 0.0F, "x second padding unchanged");
        ASSERT_EQ_FLT(x[5], 83.0F, 0.0F, "x third padding unchanged");
    }

    TEST_CASE("quick return leaves inputs unchanged when j is not positive");
    {
        int j = 0;
        int incv = 1;
        int incx = 1;
        float c = 0.25F;
        float s = -0.75F;
        float v[3] = {7.0F, 8.0F, 9.0F};
        float x[3] = {1.0F, 2.0F, 3.0F};

        slarp_(&j, v, &incv, x, &incx, &c, &s);

        ASSERT_EQ_FLT(v[0], 7.0F, 0.0F, "quick return keeps v[0]");
        ASSERT_EQ_FLT(v[2], 9.0F, 0.0F, "quick return keeps v[2]");
        ASSERT_EQ_FLT(x[0], 1.0F, 0.0F, "quick return keeps x[0]");
        ASSERT_EQ_FLT(x[2], 3.0F, 0.0F, "quick return keeps x[2]");
    }
}

int main(void) {
    test_slarp_basic();
    print_test_summary("slarp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
