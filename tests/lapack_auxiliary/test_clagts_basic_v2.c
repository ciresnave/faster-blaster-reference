/* Deterministic subset coverage for clagts_ */
#include "../test_common.h"

extern void clagts_(int *job, int *n, float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *d,
                    int *in, float _Complex *y, float _Complex *tol, int *info);

static void test_clagts_basic_v2(void) {
    TEST_SUITE("clagts_ basic v2");

    TEST_CASE("Subset no-pivot solve preserves trailing complex guards");
    {
        int job = 1;
        int n = 3;
        float _Complex a[5] = {__builtin_complex(2.0F, 0.0F), __builtin_complex(3.0F, 0.0F), __builtin_complex(4.0F, 0.0F),
                               __builtin_complex(55.0F, 550.0F), __builtin_complex(56.0F, 560.0F)};
        float _Complex b[4] = {__builtin_complex(1.0F, 0.0F), __builtin_complex(-2.0F, 0.0F),
                               __builtin_complex(57.0F, 570.0F), __builtin_complex(58.0F, 580.0F)};
        float _Complex c[4] = {__builtin_complex(0.25F, 0.0F), __builtin_complex(-0.5F, 0.0F),
                               __builtin_complex(59.0F, 590.0F), __builtin_complex(60.0F, 600.0F)};
        float _Complex d[3] = {__builtin_complex(0.5F, 0.0F), __builtin_complex(61.0F, 610.0F),
                               __builtin_complex(62.0F, 620.0F)};
        int in[5] = {0, 0, 0, 99, 98};
        float _Complex y[5] = {__builtin_complex(1.25F, 4.75F), __builtin_complex(-3.6875F, 5.1875F),
                               __builtin_complex(4.0F, -4.0F), __builtin_complex(77.0F, 770.0F),
                               __builtin_complex(78.0F, 780.0F)};
        float _Complex tol = __builtin_complex(0.0F, 0.0F);
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "clagts subset no-pivot info");
        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "clagts subset no-pivot x0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "clagts subset no-pivot x0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), -1.0F, 1.0e-5F, "clagts subset no-pivot x1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 1.0F, 1.0e-5F, "clagts subset no-pivot x1 imag");
        ASSERT_EQ_FLT(crealf(y[2]), 0.5F, 1.0e-5F, "clagts subset no-pivot x2 real");
        ASSERT_EQ_FLT(cimagf(y[2]), -0.5F, 1.0e-5F, "clagts subset no-pivot x2 imag");
        ASSERT_EQ_FLT(crealf(y[3]), 77.0F, 1.0e-5F, "clagts subset no-pivot guard real");
        ASSERT_EQ_FLT(cimagf(y[3]), 770.0F, 1.0e-4F, "clagts subset no-pivot guard imag");
    }

    TEST_CASE("Subset transpose solve preserves trailing complex guards");
    {
        int job = 2;
        int n = 3;
        float _Complex a[5] = {__builtin_complex(2.0F, 0.0F), __builtin_complex(3.0F, 0.0F), __builtin_complex(4.0F, 0.0F),
                               __builtin_complex(55.0F, 550.0F), __builtin_complex(56.0F, 560.0F)};
        float _Complex b[4] = {__builtin_complex(1.0F, 0.0F), __builtin_complex(-2.0F, 0.0F),
                               __builtin_complex(57.0F, 570.0F), __builtin_complex(58.0F, 580.0F)};
        float _Complex c[4] = {__builtin_complex(0.25F, 0.0F), __builtin_complex(-0.5F, 0.0F),
                               __builtin_complex(59.0F, 590.0F), __builtin_complex(60.0F, 600.0F)};
        float _Complex d[3] = {__builtin_complex(0.5F, 0.0F), __builtin_complex(61.0F, 610.0F),
                               __builtin_complex(62.0F, 620.0F)};
        int in[5] = {0, 0, 0, 99, 98};
        float _Complex y[5] = {__builtin_complex(3.0F, -1.75F), __builtin_complex(9.0F, -3.875F),
                               __builtin_complex(-8.25F, 13.5625F), __builtin_complex(77.0F, 770.0F),
                               __builtin_complex(78.0F, 780.0F)};
        float _Complex tol = __builtin_complex(0.0F, 0.0F);
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "clagts subset transpose info");
        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "clagts subset transpose x0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), -1.0F, 1.0e-5F, "clagts subset transpose x0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), 2.0F, 1.0e-5F, "clagts subset transpose x1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 0.5F, 1.0e-5F, "clagts subset transpose x1 imag");
        ASSERT_EQ_FLT(crealf(y[2]), -1.0F, 1.0e-5F, "clagts subset transpose x2 real");
        ASSERT_EQ_FLT(cimagf(y[2]), 3.0F, 1.0e-5F, "clagts subset transpose x2 imag");
        ASSERT_EQ_FLT(crealf(y[4]), 78.0F, 1.0e-5F, "clagts subset transpose guard real");
        ASSERT_EQ_FLT(cimagf(y[4]), 780.0F, 1.0e-4F, "clagts subset transpose guard imag");
    }

    TEST_CASE("Subset pivot solve uses only the active complex block");
    {
        int job = 1;
        int n = 2;
        float _Complex a[4] = {__builtin_complex(2.0F, 0.0F), __builtin_complex(4.0F, 0.0F),
                               __builtin_complex(55.0F, 550.0F), __builtin_complex(56.0F, 560.0F)};
        float _Complex b[3] = {__builtin_complex(3.0F, 0.0F), __builtin_complex(57.0F, 570.0F),
                               __builtin_complex(58.0F, 580.0F)};
        float _Complex c[3] = {__builtin_complex(0.5F, 0.0F), __builtin_complex(59.0F, 590.0F),
                               __builtin_complex(60.0F, 600.0F)};
        float _Complex d[2] = {__builtin_complex(0.0F, 0.0F), __builtin_complex(61.0F, 610.0F)};
        int in[4] = {1, 0, 99, 98};
        float _Complex y[4] = {__builtin_complex(-4.5F, 4.75F), __builtin_complex(-1.0F, 5.5F),
                               __builtin_complex(77.0F, 770.0F), __builtin_complex(78.0F, 780.0F)};
        float _Complex tol = __builtin_complex(0.0F, 0.0F);
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "clagts subset pivot info");
        ASSERT_EQ_FLT(crealf(y[0]), 1.0F, 1.0e-5F, "clagts subset pivot x0 real");
        ASSERT_EQ_FLT(cimagf(y[0]), 2.0F, 1.0e-5F, "clagts subset pivot x0 imag");
        ASSERT_EQ_FLT(crealf(y[1]), -1.0F, 1.0e-5F, "clagts subset pivot x1 real");
        ASSERT_EQ_FLT(cimagf(y[1]), 0.5F, 1.0e-5F, "clagts subset pivot x1 imag");
        ASSERT_EQ_FLT(crealf(y[2]), 77.0F, 1.0e-5F, "clagts subset pivot guard real");
        ASSERT_EQ_FLT(cimagf(y[2]), 770.0F, 1.0e-4F, "clagts subset pivot guard imag");
    }

    TEST_CASE("Subset negative job perturbs only the active complex diagonal");
    {
        int job = -1;
        int n = 1;
        float _Complex a[3] = {__builtin_complex(0.0F, 0.0F), __builtin_complex(55.0F, 550.0F), __builtin_complex(56.0F, 560.0F)};
        float _Complex b[2] = {__builtin_complex(0.0F, 0.0F), __builtin_complex(57.0F, 570.0F)};
        float _Complex c[2] = {__builtin_complex(0.0F, 0.0F), __builtin_complex(58.0F, 580.0F)};
        float _Complex d[2] = {__builtin_complex(0.0F, 0.0F), __builtin_complex(59.0F, 590.0F)};
        int in[3] = {0, 99, 98};
        float _Complex y[3] = {__builtin_complex(2.0F, -4.0F), __builtin_complex(77.0F, 770.0F),
                               __builtin_complex(78.0F, 780.0F)};
        float _Complex tol = __builtin_complex(0.0F, 0.0F);
        int info = -1;

        clagts_(&job, &n, a, b, c, d, in, y, &tol, &info);

        ASSERT_EQ_INT(info, 0, "clagts subset perturb info");
        ASSERT_TRUE(crealf(tol) > 0.0F, "clagts subset perturb updates tol");
        ASSERT_EQ_FLT(cimagf(tol), 0.0F, 1.0e-7F, "clagts subset perturb tol imag");
        ASSERT_EQ_FLT(crealf(y[0]), 2.0F / crealf(tol), 16.0F, "clagts subset perturb real");
        ASSERT_EQ_FLT(cimagf(y[0]), -4.0F / crealf(tol), 16.0F, "clagts subset perturb imag");
        ASSERT_EQ_FLT(crealf(y[1]), 77.0F, 1.0e-5F, "clagts subset perturb guard real");
        ASSERT_EQ_FLT(cimagf(y[1]), 770.0F, 1.0e-4F, "clagts subset perturb guard imag");
    }
}

int main(void) {
    srand(42);
    test_clagts_basic_v2();
    print_test_summary("clagts_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
