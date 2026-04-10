/* Test for cgebd2_ */
#include "../test_common.h"

extern void cgebd2_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                    float _Complex *taup, float _Complex *work, int *info);

#define REALPARTF(c) (((float *)&(c))[0])
#define IMAGPARTF(c) (((float *)&(c))[1])

static float _Complex make_complexf(float real, float imag) {
    float _Complex value = 0.0F;
    REALPARTF(value) = real;
    IMAGPARTF(value) = imag;
    return value;
}

static void test_cgebd2_basic(void) {
    TEST_SUITE("cgebd2_ basic");

    TEST_CASE("rejects negative m");
    {
        int m = -1;
        int n = 1;
        float _Complex a[1] = {make_complexf(4.0F, 0.0F)};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[1] = {0.0F};
        float _Complex taup[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        int info = 0;
        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(-1, info, "cgebd2_: negative m");
    }

    TEST_CASE("rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        float _Complex a[2] = {make_complexf(4.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[1] = {0.0F};
        float _Complex taup[1] = {0.0F};
        float _Complex work[1] = {0.0F};
        int info = 0;
        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(-4, info, "cgebd2_: invalid lda");
    }

    TEST_CASE("one by one copies diagonal");
    {
        int m = 1;
        int n = 1;
        float _Complex a[1] = {make_complexf(4.0F, 0.0F)};
        int lda = 1;
        float d[1] = {-1.0F};
        float e[1] = {-2.0F};
        float _Complex tauq[1] = {make_complexf(-3.0F, 1.0F)};
        float _Complex taup[1] = {make_complexf(-4.0F, 1.0F)};
        float _Complex work[1] = {0.0F};
        int info = -1;
        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "cgebd2_: one by one info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-6F, "cgebd2_: one by one diagonal");
        ASSERT_EQ_FLT(e[0], -2.0F, 1.0e-6F, "cgebd2_: one by one e unchanged");
        ASSERT_EQ_FLT(REALPARTF(tauq[0]), 0.0F, 1.0e-6F, "cgebd2_: one by one tauq real");
        ASSERT_EQ_FLT(IMAGPARTF(tauq[0]), 0.0F, 1.0e-6F, "cgebd2_: one by one tauq imag");
        ASSERT_EQ_FLT(REALPARTF(taup[0]), 0.0F, 1.0e-6F, "cgebd2_: one by one taup real");
        ASSERT_EQ_FLT(IMAGPARTF(taup[0]), 0.0F, 1.0e-6F, "cgebd2_: one by one taup imag");
    }

    TEST_CASE("already bidiagonal two by two stays bidiagonal");
    {
        int m = 2;
        int n = 2;
        float _Complex a[4] = {make_complexf(4.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(1.0F, 0.0F),
                               make_complexf(3.0F, 0.0F)};
        int lda = 2;
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[2] = {make_complexf(-1.0F, 0.0F), make_complexf(-1.0F, 0.0F)};
        float _Complex taup[2] = {make_complexf(-1.0F, 0.0F), make_complexf(-1.0F, 0.0F)};
        float _Complex work[2] = {0.0F, 0.0F};
        int info = -1;
        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);
        ASSERT_EQ_INT(0, info, "cgebd2_: bidiagonal info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-6F, "cgebd2_: bidiagonal d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0e-6F, "cgebd2_: bidiagonal d1");
        ASSERT_EQ_FLT(e[0], 1.0F, 1.0e-6F, "cgebd2_: bidiagonal e0");
        ASSERT_EQ_FLT(REALPARTF(tauq[0]), 0.0F, 1.0e-6F, "cgebd2_: bidiagonal tauq0 real");
        ASSERT_EQ_FLT(REALPARTF(taup[0]), 0.0F, 1.0e-6F, "cgebd2_: bidiagonal taup0 real");
    }

    TEST_CASE("n=0 quick return");
    {
        int m = 3, n = 0, lda = 3, info = -1;
        cgebd2_(&m, &n, NULL, &lda, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(0, info, "cgebd2_: n=0 info");
    }

    TEST_CASE("rejects negative n");
    {
        int m = 1, n = -1, lda = 1, info = 0;
        float _Complex a[1] = {make_complexf(1.0F, 0.0F)};
        cgebd2_(&m, &n, a, &lda, NULL, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(-2, info, "cgebd2_: negative n");
    }
}

int main(void) {
    srand(42);
    test_cgebd2_basic();
    print_test_summary("cgebd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef REALPARTF
#undef IMAGPARTF
