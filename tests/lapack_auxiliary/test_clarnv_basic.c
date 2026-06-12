/* Tests for clarnv_ */
#include "../test_common.h"

extern void clarnv_(int *idist, int *iseed, int *n, float _Complex *x);

static void test_clarnv_unit_disk_exact(void) {
    TEST_SUITE("clarnv_ basic");
    TEST_CASE("Generates the exact unit-disk sequence for a fixed seed");
    {
        int idist = 4;
        int n = 3;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex x[3] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

        clarnv_(&idist, iseed, &n, x);

        ASSERT_EQ_FLT(crealf(x[0]), 0.7009414837862099F, 2.0e-6F, "clarnv first real");
        ASSERT_EQ_FLT(cimagf(x[0]), -0.4419509464203258F, 2.0e-6F, "clarnv first imag");
        ASSERT_EQ_FLT(crealf(x[1]), 0.38316974210357585F, 2.0e-6F, "clarnv second real");
        ASSERT_EQ_FLT(cimagf(x[1]), -0.7953081198541025F, 2.0e-6F, "clarnv second imag");
        ASSERT_EQ_FLT(crealf(x[2]), -0.7986290448609894F, 2.0e-6F, "clarnv third real");
        ASSERT_EQ_FLT(cimagf(x[2]), -0.4538676965405322F, 2.0e-6F, "clarnv third imag");
        ASSERT_EQ_INT(iseed[0], 2384, "clarnv seed0");
        ASSERT_EQ_INT(iseed[1], 3667, "clarnv seed1");
        ASSERT_EQ_INT(iseed[2], 635, "clarnv seed2");
        ASSERT_EQ_INT(iseed[3], 1229, "clarnv seed3");
    }
}

static void test_clarnv_quick_return(void) {
    TEST_CASE("Quick return when n is zero");
    {
        int idist = 5;
        int n = 0;
        int seed[4] = {9, 11, 13, 15};
        float _Complex x[2] = {csetf(2.0F, -3.0F), csetf(-4.0F, 5.0F)};

        clarnv_(&idist, seed, &n, x);

        ASSERT_EQ_INT(seed[0], 9, "clarnv_ quick return leaves seed[0] unchanged");
        ASSERT_EQ_INT(seed[1], 11, "clarnv_ quick return leaves seed[1] unchanged");
        ASSERT_EQ_INT(seed[2], 13, "clarnv_ quick return leaves seed[2] unchanged");
        ASSERT_EQ_INT(seed[3], 15, "clarnv_ quick return leaves seed[3] unchanged");
        ASSERT_EQ_FLT(cabsf(x[0] - csetf(2.0F, -3.0F)), 0.0F, 0.0F, "clarnv_ quick return leaves output unchanged");
        ASSERT_EQ_FLT(cabsf(x[1] - csetf(-4.0F, 5.0F)), 0.0F, 0.0F,
                      "clarnv_ quick return leaves trailing output unchanged");
    }
}

int main(void) {
    test_clarnv_unit_disk_exact();
    test_clarnv_quick_return();
    print_test_summary("clarnv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
