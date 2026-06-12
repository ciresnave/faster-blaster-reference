/* Tests for slaks_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slaks_(int *n, float *d, float *e, int *k, float *c, float *s);

static void test_slaks_basic(void) {
    TEST_SUITE("slaks_ basic");

    TEST_CASE("invalid arguments return zero disc");
    {
        int n = 0;
        int k = 0;
        float d[1] = {7.0F};
        float e[1] = {3.0F};
        float c = -1.0F;
        float s = -1.0F;

        slaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_FLT(c, 0.0F, 0.0F, "slaks invalid center");
        ASSERT_EQ_FLT(s, 0.0F, 0.0F, "slaks invalid radius");
    }

    TEST_CASE("first row uses the first off-diagonal only");
    {
        int n = 4;
        int k = 1;
        float d[4] = {4.0F, -2.0F, 7.0F, 1.5F};
        float e[3] = {-1.25F, 3.5F, -2.0F};
        float c = 0.0F;
        float s = 0.0F;

        slaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_FLT(c, 4.0F, 0.0F, "slaks first center");
        ASSERT_EQ_FLT(s, 1.25F, 0.0F, "slaks first radius");
    }

    TEST_CASE("interior row sums both adjacent off-diagonals");
    {
        int n = 4;
        int k = 2;
        float d[4] = {4.0F, -2.0F, 7.0F, 1.5F};
        float e[3] = {-1.25F, 3.5F, -2.0F};
        float c = 0.0F;
        float s = 0.0F;

        slaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_FLT(c, -2.0F, 0.0F, "slaks interior center");
        ASSERT_EQ_FLT(s, 4.75F, 0.0F, "slaks interior radius");
    }

    TEST_CASE("last row uses the trailing off-diagonal only");
    {
        int n = 4;
        int k = 4;
        float d[4] = {4.0F, -2.0F, 7.0F, 1.5F};
        float e[3] = {-1.25F, 3.5F, -2.0F};
        float c = 0.0F;
        float s = 0.0F;

        slaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_FLT(c, 1.5F, 0.0F, "slaks last center");
        ASSERT_EQ_FLT(s, 2.0F, 0.0F, "slaks last radius");
    }

    TEST_CASE("single element matrix has zero radius");
    {
        int n = 1;
        int k = 1;
        float d[1] = {-6.0F};
        float e[1] = {123.0F};
        float c = 0.0F;
        float s = 0.0F;

        slaks_(&n, d, e, &k, &c, &s);

        ASSERT_EQ_FLT(c, -6.0F, 0.0F, "slaks single center");
        ASSERT_EQ_FLT(s, 0.0F, 0.0F, "slaks single radius");
    }
}

int main(void) {
    srand(42);
    test_slaks_basic();
    print_test_summary("slaks_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
