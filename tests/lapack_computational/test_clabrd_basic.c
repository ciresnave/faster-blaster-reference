/* Test for clabrd_ */
#include "../test_common.h"

extern void clabrd_(int *m, int *n, int *nb, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                    float _Complex *taup, float _Complex *x, int *ldx, float _Complex *y, int *ldy);

#define REALPARTF(c) (((float *)&(c))[0])
#define IMAGPARTF(c) (((float *)&(c))[1])

static float _Complex make_complexf(float real, float imag) {
    float _Complex value = 0.0F;
    REALPARTF(value) = real;
    IMAGPARTF(value) = imag;
    return value;
}

static void test_clabrd_basic(void) {
    TEST_SUITE("clabrd_ basic");

    TEST_CASE("zero dimensions leave outputs unchanged");
    {
        int m = 0;
        int n = 2;
        int nb = 1;
        float _Complex a[1] = {make_complexf(5.0F, 0.0F)};
        int lda = 1;
        float d[1] = {-1.0F};
        float e[1] = {-2.0F};
        float _Complex tauq[1] = {make_complexf(-3.0F, 1.0F)};
        float _Complex taup[1] = {make_complexf(-4.0F, 1.0F)};
        float _Complex x[1] = {make_complexf(7.0F, 1.0F)};
        int ldx = 1;
        float _Complex y[1] = {make_complexf(8.0F, 1.0F)};
        int ldy = 1;
        clabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_FLT(d[0], -1.0F, 1.0e-6F, "clabrd_: zero dims d unchanged");
        ASSERT_EQ_FLT(REALPARTF(tauq[0]), -3.0F, 1.0e-6F, "clabrd_: zero dims tauq unchanged");
        ASSERT_EQ_FLT(REALPARTF(x[0]), 7.0F, 1.0e-6F, "clabrd_: zero dims x unchanged");
    }

    TEST_CASE("one by one copies diagonal and zeroes taus");
    {
        int m = 1;
        int n = 1;
        int nb = 1;
        float _Complex a[1] = {make_complexf(4.0F, 0.0F)};
        int lda = 1;
        float d[1] = {-1.0F};
        float e[1] = {-2.0F};
        float _Complex tauq[1] = {make_complexf(-3.0F, 1.0F)};
        float _Complex taup[1] = {make_complexf(-4.0F, 1.0F)};
        float _Complex x[1] = {make_complexf(7.0F, 1.0F)};
        int ldx = 1;
        float _Complex y[1] = {make_complexf(8.0F, 1.0F)};
        int ldy = 1;
        clabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-6F, "clabrd_: one by one d");
        ASSERT_EQ_FLT(REALPARTF(tauq[0]), 0.0F, 1.0e-6F, "clabrd_: one by one tauq real");
        ASSERT_EQ_FLT(REALPARTF(taup[0]), 0.0F, 1.0e-6F, "clabrd_: one by one taup real");
        ASSERT_EQ_FLT(REALPARTF(x[0]), 7.0F, 1.0e-6F, "clabrd_: one by one x unchanged");
        ASSERT_EQ_FLT(REALPARTF(y[0]), 8.0F, 1.0e-6F, "clabrd_: one by one y unchanged");
    }

    TEST_CASE("two by two single step yields zero x tail when taup is zero");
    {
        int m = 2;
        int n = 2;
        int nb = 1;
        float _Complex a[4] = {make_complexf(4.0F, 0.0F), make_complexf(3.0F, 0.0F), make_complexf(2.0F, 0.0F),
                               make_complexf(5.0F, 0.0F)};
        int lda = 2;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[1] = {0.0F};
        float _Complex taup[1] = {make_complexf(1.0F, 0.0F)};
        float _Complex x[2] = {make_complexf(9.0F, 0.0F), make_complexf(9.0F, 0.0F)};
        int ldx = 2;
        float _Complex y[2] = {make_complexf(7.0F, 0.0F), make_complexf(7.0F, 0.0F)};
        int ldy = 2;
        clabrd_(&m, &n, &nb, a, &lda, d, e, tauq, taup, x, &ldx, y, &ldy);
        ASSERT_EQ_FLT(REALPARTF(taup[0]), 0.0F, 1.0e-6F, "clabrd_: taup zero for n=2 real");
        ASSERT_EQ_FLT(IMAGPARTF(taup[0]), 0.0F, 1.0e-6F, "clabrd_: taup zero for n=2 imag");
        ASSERT_EQ_FLT(REALPARTF(x[1]), 0.0F, 1.0e-6F, "clabrd_: x tail zero real");
        ASSERT_EQ_FLT(IMAGPARTF(x[1]), 0.0F, 1.0e-6F, "clabrd_: x tail zero imag");
    }
}

int main(void) {
    srand(42);
    test_clabrd_basic();
    print_test_summary("clabrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef REALPARTF
#undef IMAGPARTF
