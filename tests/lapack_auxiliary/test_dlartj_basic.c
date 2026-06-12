/* Tests for dlartj_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlartj_(double *c, double *s, double *c_inv, double *s_inv);

static void apply_rotation(double c, double s, double x, double y, double *x_out, double *y_out) {
    *x_out = (c * x) - (s * y);
    *y_out = (s * x) + (c * y);
}

static void test_dlartj_basic(void) {
    TEST_SUITE("dlartj_ basic");

    TEST_CASE("Returns the inverse rotation coefficients");
    {
        double c = 0.6;
        double s = 0.8;
        double c_inv = -9.0;
        double s_inv = 7.0;

        dlartj_(&c, &s, &c_inv, &s_inv);

        ASSERT_EQ_DBL(c_inv, 0.6, 1.0e-12, "dlartj copies cosine into inverse");
        ASSERT_EQ_DBL(s_inv, -0.8, 1.0e-12, "dlartj negates sine for inverse");
    }

    TEST_CASE("Inverse coefficients undo the forward rotation");
    {
        double c = 0.8;
        double s = -0.6;
        double c_inv = 0.0;
        double s_inv = 0.0;
        double x = 2.5;
        double y = -1.25;
        double rotated_x = 0.0;
        double rotated_y = 0.0;
        double recovered_x = 0.0;
        double recovered_y = 0.0;

        dlartj_(&c, &s, &c_inv, &s_inv);
        apply_rotation(c, s, x, y, &rotated_x, &rotated_y);
        apply_rotation(c_inv, s_inv, rotated_x, rotated_y, &recovered_x, &recovered_y);

        ASSERT_EQ_DBL(recovered_x, x, 1.0e-12, "dlartj inverse recovers x");
        ASSERT_EQ_DBL(recovered_y, y, 1.0e-12, "dlartj inverse recovers y");
    }

    TEST_CASE("Identity rotation stays unchanged");
    {
        double c = 1.0;
        double s = 0.0;
        double c_inv = -1.0;
        double s_inv = -1.0;

        dlartj_(&c, &s, &c_inv, &s_inv);

        ASSERT_EQ_DBL(c_inv, 1.0, 0.0, "dlartj identity cosine");
        ASSERT_EQ_DBL(s_inv, 0.0, 0.0, "dlartj identity sine");
    }
}

int main(void) {
    srand(42);
    test_dlartj_basic();
    print_test_summary("dlartj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
