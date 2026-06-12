/* Deterministic edge-case tests for ztrexc_. */
#include "../test_common.h"
#include <stdlib.h>

extern void ztrexc_(const char *compq, const int *n, double _Complex *t, const int *ldt, double _Complex *q,
                    const int *ldq, int *ifst, int *ilst, int *info);

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_ztrexc_basic(void) {
    TEST_SUITE("ztrexc_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        char compq = 'X';
        int n = 0;
        int ldt = 1;
        int ldq = 1;
        int ifst = 1;
        int ilst = 1;
        int info = 0;
        double _Complex t[1] = {make_zc(0.0, 0.0)};
        double _Complex q[1] = {make_zc(0.0, 0.0)};

        ztrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, &info);
        ASSERT_EQ_INT(info, -1, "ztrexc_ rejects invalid compq");

        compq = 'N';
        n = -1;
        info = 0;
        ztrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, &info);
        ASSERT_EQ_INT(info, -2, "ztrexc_ rejects negative n");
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
        double _Complex t[1] = {make_zc(3.0, -2.0)};
        double _Complex q[1] = {make_zc(1.0, 0.0)};

        ztrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, &info);
        ASSERT_EQ_INT(info, 0, "ztrexc_ accepts 1x1 no-op case");
        ASSERT_EQ_DBL(__real__ t[0], 3.0, 1.0e-12, "ztrexc_ leaves 1x1 Schur form real part unchanged");
        ASSERT_EQ_DBL(__imag__ t[0], -2.0, 1.0e-12, "ztrexc_ leaves 1x1 Schur form imaginary part unchanged");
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
        double _Complex t[4] = {make_zc(1.0, 2.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(3.0, -1.0)};
        double _Complex q[4] = {make_zc(1.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(1.0, 0.0)};

        ztrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, &info);
        ASSERT_EQ_INT(info, 0, "ztrexc_ accepts 2x2 diagonal reorder case");
        ASSERT_EQ_DBL(__real__ t[0], 3.0, 1.0e-12, "ztrexc_ moves second block real part to the top-left");
        ASSERT_EQ_DBL(__imag__ t[0], -1.0, 1.0e-12, "ztrexc_ moves second block imaginary part to the top-left");
        ASSERT_EQ_DBL(__real__ t[3], 1.0, 1.0e-12, "ztrexc_ moves first block real part to the bottom-right");
        ASSERT_EQ_DBL(__imag__ t[3], 2.0, 1.0e-12, "ztrexc_ moves first block imaginary part to the bottom-right");
    }
}

int main(void) {
    srand(42);
    test_ztrexc_basic();
    print_test_summary("ztrexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
