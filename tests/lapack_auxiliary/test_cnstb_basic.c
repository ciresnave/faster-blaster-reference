/* Tests for cnstb_ */
#include "../test_common.h"

extern void cnstb_(const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *iseed,
                   const float _Complex *work, int *info);

static void test_cnstb_basic(void) {
    TEST_SUITE("cnstb_ basic");

    TEST_CASE("fills the legal band entries with deterministic random values");
    {
        int n = 4;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex ab[12];
        float _Complex work[4] = {0};
        int info = -1;

        for (int i = 0; i < 12; ++i) {
            ab[i] = (-99.0F) + ((-99.0F) * _Complex_I);
        }

        cnstb_(&n, &kl, &ku, ab, &ldab, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "info cleared");
        ASSERT_EQ_FLT(__real__ ab[1], 0.5808261857436828F, 2.0e-6F, "cnstb entry 1 real");
        ASSERT_EQ_FLT(__imag__ ab[1], -0.3662169930484841F, 2.0e-6F, "cnstb entry 1 imag");
        ASSERT_EQ_FLT(__real__ ab[2], 0.3382618613329291F, 2.0e-6F, "cnstb entry 2 real");
        ASSERT_EQ_FLT(__imag__ ab[2], -0.7020972049570675F, 2.0e-6F, "cnstb entry 2 imag");
        ASSERT_EQ_FLT(__real__ ab[3], -0.7336111976940640F, 2.0e-6F, "cnstb entry 3 real");
        ASSERT_EQ_FLT(__imag__ ab[3], -0.41691749955287666F, 2.0e-6F, "cnstb entry 3 imag");
        ASSERT_EQ_FLT(__real__ ab[4], 0.03383163661802713F, 2.0e-6F, "cnstb entry 4 real");
        ASSERT_EQ_FLT(__imag__ ab[4], 0.7374412893032498F, 2.0e-6F, "cnstb entry 4 imag");
        ASSERT_EQ_FLT(__real__ ab[5], -0.05589399794199628F, 2.0e-6F, "cnstb entry 5 real");
        ASSERT_EQ_FLT(__imag__ ab[5], -0.769480399013436F, 2.0e-6F, "cnstb entry 5 imag");
        ASSERT_EQ_FLT(__real__ ab[6], -0.4047567171150671F, 2.0e-6F, "cnstb entry 6 real");
        ASSERT_EQ_FLT(__imag__ ab[6], 0.3158566330273255F, 2.0e-6F, "cnstb entry 6 imag");
        ASSERT_EQ_FLT(__real__ ab[7], -0.3005844212840127F, 2.0e-6F, "cnstb entry 7 real");
        ASSERT_EQ_FLT(__imag__ ab[7], 0.29867100730710827F, 2.0e-6F, "cnstb entry 7 imag");
        ASSERT_EQ_FLT(__real__ ab[8], -0.11354740271410634F, 2.0e-6F, "cnstb entry 8 real");
        ASSERT_EQ_FLT(__imag__ ab[8], 0.38808819743573025F, 2.0e-6F, "cnstb entry 8 imag");
        ASSERT_EQ_FLT(__real__ ab[9], -0.2829322119816412F, 2.0e-6F, "cnstb entry 9 real");
        ASSERT_EQ_FLT(__imag__ ab[9], -0.19577189325749264F, 2.0e-6F, "cnstb entry 9 imag");
        ASSERT_EQ_FLT(__real__ ab[10], -0.5478367284523679F, 2.0e-6F, "cnstb entry 10 real");
        ASSERT_EQ_FLT(__imag__ ab[10], 0.06257943854141408F, 2.0e-6F, "cnstb entry 10 imag");
        ASSERT_EQ_FLT(__real__ ab[0], -99.0F, 0.0F, "leading out-of-band storage unchanged");
        ASSERT_EQ_FLT(__imag__ ab[0], -99.0F, 0.0F, "leading out-of-band imag unchanged");
        ASSERT_EQ_FLT(__real__ ab[11], -99.0F, 0.0F, "out-of-band storage unchanged");
        ASSERT_EQ_FLT(__imag__ ab[11], -99.0F, 0.0F, "out-of-band imag unchanged");
        ASSERT_EQ_INT(iseed[0], 1973, "cnstb seed0");
        ASSERT_EQ_INT(iseed[1], 3501, "cnstb seed1");
        ASSERT_EQ_INT(iseed[2], 3398, "cnstb seed2");
        ASSERT_EQ_INT(iseed[3], 4021, "cnstb seed3");
    }

    TEST_CASE("reports too-small ldab and supports zero size quick return");
    {
        int n = 4;
        int kl = 1;
        int ku = 1;
        int ldab = 2;
        int iseed[4] = {1, 2, 3, 5};
        float _Complex ab[8] = {0};
        float _Complex work[4] = {0};
        int info = 0;

        cnstb_(&n, &kl, &ku, ab, &ldab, iseed, work, &info);
        ASSERT_EQ_INT(info, -5, "ldab info");

        n = 0;
        ldab = 3;
        info = -1;
        cnstb_(&n, &kl, &ku, ab, &ldab, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
    }
}

int main(void) {
    test_cnstb_basic();
    print_test_summary("cnstb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
