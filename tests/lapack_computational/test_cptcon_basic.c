#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_cptcon_basic(void) {
    TEST_SUITE("cptcon_ basic");

    TEST_CASE("negative n reports an error");
    {
        int n = -2;
        int info = 77;
        float d[1] = {1.0F};
        float _Complex e[1] = {0.0F};
        float anorm = 5.0F;
        float rcond = 9.0F;
        float work[1] = {0.0F};

        cptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-1, info, "cptcon negative n info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "cptcon negative n resets rcond");
    }

    TEST_CASE("n=0 quick-return sets unit reciprocal condition number");
    {
        int n = 0;
        int info = -123;
        float d[1] = {NAN};
        float _Complex e[1] = {0.0F};
        float anorm = 7.0F;
        float rcond = -1.0F;
        float work[1] = {-0.0F};
        const float expected_d[1] = {NAN};
        const float _Complex expected_e[1] = {0.0F};
        const float expected_work[1] = {-0.0F};

        cptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cptcon n=0 info");
        ASSERT_EQ_FLT(rcond, 1.0F, 0.0F, "cptcon n=0 rcond");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "cptcon preserves d");
        ASSERT_TRUE(compare_complex_float_array_ieee(e, expected_e, 1, 0.0F), "cptcon preserves e");
        ASSERT_TRUE(compare_float_array_ieee(work, expected_work, 1, 0.0F), "cptcon preserves work");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        int n = 1;
        int info = -1;
        float d[1] = {4.0F};
        float _Complex e[1] = {0.0F};
        float anorm = 8.0F;
        float rcond = -1.0F;
        float work[1] = {0.0F};

        cptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cptcon info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "cptcon rcond");
    }

    TEST_CASE("uses the smallest positive diagonal in the conservative estimate");
    {
        int n = 3;
        int info = -1;
        float d[3] = {4.0F, 2.0F, 6.0F};
        float _Complex e[2] = {csetf(0.25F, 0.5F), csetf(-0.5F, 0.25F)};
        float anorm = 8.0F;
        float expected_rcond = 48.0F / (212.0F + 69.0F * sqrtf(5.0F));
        float rcond = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};

        cptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cptcon multi-element info");
        ASSERT_EQ_FLT(rcond, expected_rcond, 1.0E-7F, "cptcon multi-element rcond");
    }

    TEST_CASE("returns zero rcond when a factored diagonal is nonpositive");
    {
        int n = 2;
        int info = -1;
        float d[2] = {4.0F, 0.0F};
        float _Complex e[1] = {csetf(0.5F, 0.0F)};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        cptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cptcon nonpositive factor info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "cptcon nonpositive factor rcond");
    }

    TEST_CASE("accounts for Hermitian off-diagonal coupling in the inverse norm");
    {
        int n = 2;
        int info = -1;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {csetf(1.0F, 1.0F)};
        float anorm = 5.0F + sqrtf(2.0F);
        float expected_rcond = 18.0F / (anorm * anorm);
        float rcond = -1.0F;
        float work[2] = {0.0F, 0.0F};

        cpttrf_(&n, d, e, &info);
        ASSERT_EQ_INT(0, info, "cpttrf factorization info");

        info = -1;
        cptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "cptcon coupled info");
        ASSERT_EQ_FLT(rcond, expected_rcond, 1.0E-5F, "cptcon coupled rcond");
    }
}

int main(void) {
    srand(42);
    test_cptcon_basic();
    print_test_summary("cptcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
