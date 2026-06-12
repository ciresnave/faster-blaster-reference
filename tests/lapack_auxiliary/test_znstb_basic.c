/* Tests for znstb_ */
#include "../test_common.h"

extern void znstb_(const int *n, const int *kl, const int *ku, double _Complex *ab, const int *ldab, int *iseed,
                   const double _Complex *work, int *info);

static void test_znstb_basic(void) {
    TEST_SUITE("znstb_ basic");

    TEST_CASE("fills the legal band entries with deterministic random values");
    {
        int n = 4;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex ab[12];
        double _Complex work[4] = {0};
        int info = -1;

        for (int i = 0; i < 12; ++i) {
            ab[i] = (-99.0) + ((-99.0) * _Complex_I);
        }

        znstb_(&n, &kl, &ku, ab, &ldab, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "info cleared");
        ASSERT_EQ_DBL(__real__ ab[1], 0.5808261857436828, 1.0e-12, "znstb entry 1 real");
        ASSERT_EQ_DBL(__imag__ ab[1], -0.3662169930484841, 1.0e-12, "znstb entry 1 imag");
        ASSERT_EQ_DBL(__real__ ab[2], 0.3382618613329291, 1.0e-12, "znstb entry 2 real");
        ASSERT_EQ_DBL(__imag__ ab[2], -0.7020972049570675, 1.0e-12, "znstb entry 2 imag");
        ASSERT_EQ_DBL(__real__ ab[3], -0.7336111976940640, 1.0e-12, "znstb entry 3 real");
        ASSERT_EQ_DBL(__imag__ ab[3], -0.41691749955287666, 1.0e-12, "znstb entry 3 imag");
        ASSERT_EQ_DBL(__real__ ab[4], 0.03383163661802713, 1.0e-12, "znstb entry 4 real");
        ASSERT_EQ_DBL(__imag__ ab[4], 0.7374412893032498, 1.0e-12, "znstb entry 4 imag");
        ASSERT_EQ_DBL(__real__ ab[5], -0.05589399794199628, 1.0e-12, "znstb entry 5 real");
        ASSERT_EQ_DBL(__imag__ ab[5], -0.769480399013436, 1.0e-12, "znstb entry 5 imag");
        ASSERT_EQ_DBL(__real__ ab[6], -0.4047567171150671, 1.0e-12, "znstb entry 6 real");
        ASSERT_EQ_DBL(__imag__ ab[6], 0.3158566330273255, 1.0e-12, "znstb entry 6 imag");
        ASSERT_EQ_DBL(__real__ ab[7], -0.3005844212840127, 1.0e-12, "znstb entry 7 real");
        ASSERT_EQ_DBL(__imag__ ab[7], 0.29867100730710827, 1.0e-12, "znstb entry 7 imag");
        ASSERT_EQ_DBL(__real__ ab[8], -0.11354740271410634, 1.0e-12, "znstb entry 8 real");
        ASSERT_EQ_DBL(__imag__ ab[8], 0.38808819743573025, 1.0e-12, "znstb entry 8 imag");
        ASSERT_EQ_DBL(__real__ ab[9], -0.2829322119816412, 1.0e-12, "znstb entry 9 real");
        ASSERT_EQ_DBL(__imag__ ab[9], -0.19577189325749264, 1.0e-12, "znstb entry 9 imag");
        ASSERT_EQ_DBL(__real__ ab[10], -0.5478367284523679, 1.0e-12, "znstb entry 10 real");
        ASSERT_EQ_DBL(__imag__ ab[10], 0.06257943854141408, 1.0e-12, "znstb entry 10 imag");
        ASSERT_EQ_DBL(__real__ ab[0], -99.0, 0.0, "leading out-of-band storage unchanged");
        ASSERT_EQ_DBL(__imag__ ab[0], -99.0, 0.0, "leading out-of-band imag unchanged");
        ASSERT_EQ_DBL(__real__ ab[11], -99.0, 0.0, "out-of-band storage unchanged");
        ASSERT_EQ_DBL(__imag__ ab[11], -99.0, 0.0, "out-of-band imag unchanged");
        ASSERT_EQ_INT(iseed[0], 1973, "znstb seed0");
        ASSERT_EQ_INT(iseed[1], 3501, "znstb seed1");
        ASSERT_EQ_INT(iseed[2], 3398, "znstb seed2");
        ASSERT_EQ_INT(iseed[3], 4021, "znstb seed3");
    }

    TEST_CASE("reports too-small ldab and supports zero size quick return");
    {
        int n = 4;
        int kl = 1;
        int ku = 1;
        int ldab = 2;
        int iseed[4] = {1, 2, 3, 5};
        double _Complex ab[8] = {0};
        double _Complex work[4] = {0};
        int info = 0;

        znstb_(&n, &kl, &ku, ab, &ldab, iseed, work, &info);
        ASSERT_EQ_INT(info, -5, "ldab info");

        n = 0;
        ldab = 3;
        info = -1;
        znstb_(&n, &kl, &ku, ab, &ldab, iseed, work, &info);
        ASSERT_EQ_INT(info, 0, "zero size info");
    }
}

int main(void) {
    test_znstb_basic();
    print_test_summary("znstb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
