/* Tests for slartj_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slartj_(float *c, float *s, float *c_inv, float *s_inv);

static void apply_rotation(float c, float s, float x, float y, float *x_out, float *y_out) {
    *x_out = (c * x) - (s * y);
    *y_out = (s * x) + (c * y);
}

static void test_slartj_basic(void) {
    TEST_SUITE("slartj_ basic");

    TEST_CASE("Returns the inverse rotation coefficients");
    {
        float c = 0.6F;
        float s = 0.8F;
        float c_inv = -9.0F;
        float s_inv = 7.0F;

        slartj_(&c, &s, &c_inv, &s_inv);

        ASSERT_EQ_FLT(c_inv, 0.6F, 1.0e-6F, "slartj copies cosine into inverse");
        ASSERT_EQ_FLT(s_inv, -0.8F, 1.0e-6F, "slartj negates sine for inverse");
    }

    TEST_CASE("Inverse coefficients undo the forward rotation");
    {
        float c = 0.8F;
        float s = -0.6F;
        float c_inv = 0.0F;
        float s_inv = 0.0F;
        float x = 2.5F;
        float y = -1.25F;
        float rotated_x = 0.0F;
        float rotated_y = 0.0F;
        float recovered_x = 0.0F;
        float recovered_y = 0.0F;

        slartj_(&c, &s, &c_inv, &s_inv);
        apply_rotation(c, s, x, y, &rotated_x, &rotated_y);
        apply_rotation(c_inv, s_inv, rotated_x, rotated_y, &recovered_x, &recovered_y);

        ASSERT_EQ_FLT(recovered_x, x, 1.0e-6F, "slartj inverse recovers x");
        ASSERT_EQ_FLT(recovered_y, y, 1.0e-6F, "slartj inverse recovers y");
    }

    TEST_CASE("Identity rotation stays unchanged");
    {
        float c = 1.0F;
        float s = 0.0F;
        float c_inv = -1.0F;
        float s_inv = -1.0F;

        slartj_(&c, &s, &c_inv, &s_inv);

        ASSERT_EQ_FLT(c_inv, 1.0F, 0.0F, "slartj identity cosine");
        ASSERT_EQ_FLT(s_inv, 0.0F, 0.0F, "slartj identity sine");
    }
}

int main(void) {
    srand(42);
    test_slartj_basic();
    print_test_summary("slartj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
