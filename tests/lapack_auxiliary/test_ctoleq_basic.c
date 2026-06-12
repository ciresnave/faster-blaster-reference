/* Tests for ctoleq_ */
#include "../test_common.h"

extern void ctoleq_(float *a_re, float *a_im, float *b_re, float *b_im, float *eps, int *result);

static void test_ctoleq_basic(void) {
    TEST_SUITE("ctoleq_ basic");

    TEST_CASE("Exact equality passes with zero epsilon");
    {
        float a_re = 1.5F;
        float a_im = -2.0F;
        float b_re = 1.5F;
        float b_im = -2.0F;
        float eps = 0.0F;
        int result = 0;

        ctoleq_(&a_re, &a_im, &b_re, &b_im, &eps, &result);

        ASSERT_EQ_INT(result, 1, "ctoleq_ exact equality");
    }

    TEST_CASE("Negative epsilon uses magnitude with unit floor");
    {
        float a_re = 0.25F;
        float a_im = -0.25F;
        float b_re = 0.2505F;
        float b_im = -0.2505F;
        float eps = -1.0e-3F;
        int result = 0;

        ctoleq_(&a_re, &a_im, &b_re, &b_im, &eps, &result);

        ASSERT_EQ_INT(result, 1, "ctoleq_ absolute epsilon");
    }

    TEST_CASE("Differences beyond tolerance fail");
    {
        float a_re = 100.0F;
        float a_im = -50.0F;
        float b_re = 102.0F;
        float b_im = -50.0F;
        float eps = 1.0e-2F;
        int result = 1;

        ctoleq_(&a_re, &a_im, &b_re, &b_im, &eps, &result);

        ASSERT_EQ_INT(result, 0, "ctoleq_ rejection case");
    }

    TEST_CASE("difference exactly on the tolerance boundary still passes");
    {
        float a_re = 1.0F;
        float a_im = 0.0F;
        float b_re = 1.1F;
        float b_im = 0.0F;
        float eps = 0.1F;
        int result = 0;

        ctoleq_(&a_re, &a_im, &b_re, &b_im, &eps, &result);

        ASSERT_EQ_INT(result, 1, "ctoleq_ boundary acceptance");
    }

    TEST_CASE("null inputs leave the result sentinel unchanged");
    {
        float a_re = 1.0F;
        float a_im = 1.0F;
        float b_re = 1.0F;
        float b_im = 1.0F;
        float eps = 1.0e-3F;
        int result = -7;

        ctoleq_(NULL, &a_im, &b_re, &b_im, &eps, &result);
        ASSERT_EQ_INT(result, -7, "ctoleq_ null a real leaves result unchanged");

        ctoleq_(&a_re, NULL, &b_re, &b_im, &eps, &result);
        ASSERT_EQ_INT(result, -7, "ctoleq_ null a imag leaves result unchanged");

        ctoleq_(&a_re, &a_im, NULL, &b_im, &eps, &result);
        ASSERT_EQ_INT(result, -7, "ctoleq_ null b real leaves result unchanged");

        ctoleq_(&a_re, &a_im, &b_re, NULL, &eps, &result);
        ASSERT_EQ_INT(result, -7, "ctoleq_ null b imag leaves result unchanged");

        ctoleq_(&a_re, &a_im, &b_re, &b_im, NULL, &result);
        ASSERT_EQ_INT(result, -7, "ctoleq_ null eps leaves result unchanged");
    }
}

int main(void) {
    srand(42);
    test_ctoleq_basic();
    print_test_summary("ctoleq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
