/* Tests for ztoleq_ */
#include "../test_common.h"

extern void ztoleq_(double *a_re, double *a_im, double *b_re, double *b_im, double *eps, int *result);

static void test_ztoleq_basic(void) {
    TEST_SUITE("ztoleq_ basic");

    TEST_CASE("Exact equality passes with zero epsilon");
    {
        double a_re = 1.5;
        double a_im = -2.0;
        double b_re = 1.5;
        double b_im = -2.0;
        double eps = 0.0;
        int result = 0;

        ztoleq_(&a_re, &a_im, &b_re, &b_im, &eps, &result);

        ASSERT_EQ_INT(result, 1, "ztoleq_ exact equality");
    }

    TEST_CASE("Negative epsilon uses magnitude with unit floor");
    {
        double a_re = 0.25;
        double a_im = -0.25;
        double b_re = 0.2505;
        double b_im = -0.2505;
        double eps = -1.0e-3;
        int result = 0;

        ztoleq_(&a_re, &a_im, &b_re, &b_im, &eps, &result);

        ASSERT_EQ_INT(result, 1, "ztoleq_ absolute epsilon");
    }

    TEST_CASE("Differences beyond tolerance fail");
    {
        double a_re = 100.0;
        double a_im = -50.0;
        double b_re = 102.0;
        double b_im = -50.0;
        double eps = 1.0e-2;
        int result = 1;

        ztoleq_(&a_re, &a_im, &b_re, &b_im, &eps, &result);

        ASSERT_EQ_INT(result, 0, "ztoleq_ rejection case");
    }

    TEST_CASE("difference exactly on the tolerance boundary still passes");
    {
        double a_re = 1.0;
        double a_im = 0.0;
        double b_re = 1.1;
        double b_im = 0.0;
        double eps = 0.1;
        int result = 0;

        ztoleq_(&a_re, &a_im, &b_re, &b_im, &eps, &result);

        ASSERT_EQ_INT(result, 1, "ztoleq_ boundary acceptance");
    }

    TEST_CASE("null inputs leave the result sentinel unchanged");
    {
        double a_re = 1.0;
        double a_im = 1.0;
        double b_re = 1.0;
        double b_im = 1.0;
        double eps = 1.0e-3;
        int result = -7;

        ztoleq_(NULL, &a_im, &b_re, &b_im, &eps, &result);
        ASSERT_EQ_INT(result, -7, "ztoleq_ null a real leaves result unchanged");

        ztoleq_(&a_re, NULL, &b_re, &b_im, &eps, &result);
        ASSERT_EQ_INT(result, -7, "ztoleq_ null a imag leaves result unchanged");

        ztoleq_(&a_re, &a_im, NULL, &b_im, &eps, &result);
        ASSERT_EQ_INT(result, -7, "ztoleq_ null b real leaves result unchanged");

        ztoleq_(&a_re, &a_im, &b_re, NULL, &eps, &result);
        ASSERT_EQ_INT(result, -7, "ztoleq_ null b imag leaves result unchanged");

        ztoleq_(&a_re, &a_im, &b_re, &b_im, NULL, &result);
        ASSERT_EQ_INT(result, -7, "ztoleq_ null eps leaves result unchanged");
    }
}

int main(void) {
    srand(42);
    test_ztoleq_basic();
    print_test_summary("ztoleq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
