/* Test for slahd_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slahd_(int *m, int *n, float *d, float *scale, float *norm, int *info);

static void test_slahd_basic(void) {
    TEST_SUITE("slahd_ basic");

    TEST_CASE("fills d with ones and resets scale and norm");
    {
        int m = 3;
        int n = 2;
        float d[3] = {5.0F, 6.0F, 7.0F};
        float scale = -1.0F;
        float norm = 4.0F;
        int info = -1;

        slahd_(&m, &n, d, &scale, &norm, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(d[0], 1.0F, 0.0F, "d[0]");
        ASSERT_EQ_FLT(d[1], 1.0F, 0.0F, "d[1]");
        ASSERT_EQ_FLT(d[2], 1.0F, 0.0F, "d[2]");
        ASSERT_EQ_FLT(scale, 1.0F, 0.0F, "scale");
        ASSERT_EQ_FLT(norm, 0.0F, 0.0F, "norm");
    }

    TEST_CASE("reports invalid dimensions without modifying outputs");
    {
        int m = -1;
        int n = 2;
        float d[1] = {5.0F};
        float scale = -1.0F;
        float norm = 4.0F;
        int info = 0;

        slahd_(&m, &n, d, &scale, &norm, &info);
        ASSERT_EQ_INT(info, -1, "negative m info");
        ASSERT_EQ_FLT(d[0], 5.0F, 0.0F, "d unchanged");

        m = 1;
        n = -1;
        info = 0;
        slahd_(&m, &n, d, &scale, &norm, &info);
        ASSERT_EQ_INT(info, -2, "negative n info");
    }
}

int main(void) {
    srand(42);
    test_slahd_basic();
    print_test_summary("slahd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
