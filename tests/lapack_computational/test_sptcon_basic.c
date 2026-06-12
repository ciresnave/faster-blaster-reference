/* Test for sptcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_sptcon_basic(void) {
    TEST_SUITE("sptcon_ basic");

    TEST_CASE("negative n reports an error");
    {
        int n = -2;
        int info = 77;
        float d[1] = {1.0F};
        float e[1] = {0.0F};
        float anorm = 5.0F;
        float rcond = 9.0F;
        float work[1] = {0.0F};

        sptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-1, info, "sptcon negative n info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "sptcon negative n resets rcond");
    }

    TEST_CASE("n=0 quick-return sets unit reciprocal condition number");
    {
        int n = 0;
        int info = -123;
        float d[1] = {NAN};
        float e[1] = {INFINITY};
        float anorm = 7.0F;
        float rcond = -1.0F;
        float work[1] = {-0.0F};
        const float expected_d[1] = {NAN};
        const float expected_e[1] = {INFINITY};
        const float expected_work[1] = {-0.0F};

        sptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "sptcon n=0 info");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "sptcon n=0 rcond");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "sptcon preserves d");
        ASSERT_TRUE(compare_float_array_ieee(e, expected_e, 1, 0.0F), "sptcon preserves e");
        ASSERT_TRUE(compare_float_array_ieee(work, expected_work, 1, 0.0F), "sptcon preserves work");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        int n = 1;
        int info = -1;
        float d[1] = {4.0F};
        float e[1] = {0.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        sptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "sptcon info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "sptcon rcond");
    }

    TEST_CASE("uses the smallest positive diagonal in the conservative estimate");
    {
        int n = 3;
        int info = -1;
        float d[3] = {4.0F, 2.0F, 6.0F};
        float e[2] = {0.25F, -0.5F};
        float anorm = 8.0F;
        float expected_rcond = 12.0F / 73.0F;
        float rcond = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};

        sptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "sptcon multi-element info");
        ASSERT_EQ_FLT(rcond, expected_rcond, 1.0E-7F, "sptcon multi-element rcond");
    }

    TEST_CASE("returns zero rcond when a factored diagonal is nonpositive");
    {
        int n = 2;
        int info = -1;
        float d[2] = {4.0F, 0.0F};
        float e[1] = {0.5F};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        sptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "sptcon nonpositive factor info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "sptcon nonpositive factor rcond");
    }

    TEST_CASE("zero anorm leaves reciprocal condition number at zero");
    {
        int n = 2;
        int info = -1;
        float d[2] = {4.0F, 2.0F};
        float e[1] = {0.5F};
        float anorm = 0.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        sptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "sptcon zero anorm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "sptcon zero anorm rcond");
    }

    TEST_CASE("conservative estimate is clamped to one");
    {
        int n = 2;
        int info = -1;
        float d[2] = {4.0F, 2.0F};
        float e[1] = {0.5F};
        float anorm = 1.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        sptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "sptcon clamp info");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "sptcon clamp rcond");
    }

    TEST_CASE("accounts for off-diagonal coupling in the inverse norm");
    {
        int n = 2;
        int info = -1;
        float d[2] = {4.0F, 3.0F};
        float e[1] = {1.0F};
        float anorm = 5.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        spttrf_(&n, d, e, &info);
        ASSERT_EQ_INT(0, info, "spttrf factorization info");

        info = -1;
        sptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "sptcon coupled info");
        ASSERT_EQ_FLT(rcond, 11.0F / 25.0F, 1.0E-6F, "sptcon coupled rcond");
    }
}

int main(void) {
    srand(42);
    test_sptcon_basic();
    print_test_summary("sptcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
