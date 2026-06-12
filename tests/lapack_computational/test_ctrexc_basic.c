/* Deterministic edge-case tests for ctrexc_. */
#include "../test_common.h"
#include <stdlib.h>

extern void ctrexc_(const char *compq, const int *n, float _Complex *t, const int *ldt, float _Complex *q,
                    const int *ldq, int *ifst, int *ilst, int *info);

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_ctrexc_basic(void) {
    TEST_SUITE("ctrexc_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        char compq = 'X';
        int n = 0;
        int ldt = 1;
        int ldq = 1;
        int ifst = 1;
        int ilst = 1;
        int info = 0;
        float _Complex t[1] = {make_cf(0.0F, 0.0F)};
        float _Complex q[1] = {make_cf(0.0F, 0.0F)};

        ctrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, &info);
        ASSERT_EQ_INT(info, -1, "ctrexc_ rejects invalid compq");

        compq = 'N';
        n = -1;
        info = 0;
        ctrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, &info);
        ASSERT_EQ_INT(info, -2, "ctrexc_ rejects negative n");
    }

    TEST_CASE("1x1 no-op leaves Schur form unchanged");
    {
        char compq = 'N';
        int n = 1;
        int ldt = 1;
        int ldq = 1;
        int ifst = 1;
        int ilst = 1;
        int info = -1;
        float _Complex t[1] = {make_cf(3.0F, -2.0F)};
        float _Complex q[1] = {make_cf(1.0F, 0.0F)};

        ctrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, &info);
        ASSERT_EQ_INT(info, 0, "ctrexc_ accepts 1x1 no-op case");
        ASSERT_EQ_FLT(__real__ t[0], 3.0F, 1.0e-6F, "ctrexc_ leaves 1x1 Schur form real part unchanged");
        ASSERT_EQ_FLT(__imag__ t[0], -2.0F, 1.0e-6F, "ctrexc_ leaves 1x1 Schur form imaginary part unchanged");
    }

    TEST_CASE("2x2 diagonal case swaps adjacent 1x1 blocks");
    {
        char compq = 'N';
        int n = 2;
        int ldt = 2;
        int ldq = 2;
        int ifst = 1;
        int ilst = 2;
        int info = -1;
        float _Complex t[4] = {make_cf(1.0F, 2.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(3.0F, -1.0F)};
        float _Complex q[4] = {make_cf(1.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F)};

        ctrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, &info);
        ASSERT_EQ_INT(info, 0, "ctrexc_ accepts 2x2 diagonal reorder case");
        ASSERT_EQ_FLT(__real__ t[0], 3.0F, 1.0e-6F, "ctrexc_ moves second block real part to the top-left");
        ASSERT_EQ_FLT(__imag__ t[0], -1.0F, 1.0e-6F, "ctrexc_ moves second block imaginary part to the top-left");
        ASSERT_EQ_FLT(__real__ t[3], 1.0F, 1.0e-6F, "ctrexc_ moves first block real part to the bottom-right");
        ASSERT_EQ_FLT(__imag__ t[3], 2.0F, 1.0e-6F, "ctrexc_ moves first block imaginary part to the bottom-right");
    }
}

int main(void) {
    srand(42);
    test_ctrexc_basic();
    print_test_summary("ctrexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
