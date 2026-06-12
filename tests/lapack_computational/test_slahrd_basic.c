/* Test for slahrd_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahrd_(int *n, int *k, int *nb, float *a, int *lda, float *tau, float *t, int *ldt, float *y, int *ldy,
                    int *info);
extern void slarfg_(const int *n, float *alpha, float *x, const int *incx, float *tau);

static void compute_expected_nb1(const float *a, int lda, float *expected_beta, float *expected_tau,
                                 float *expected_v_tail, float *expected_y) {
    const int one = 1;
    const int reflector_size = 3;
    float reflector[3] = {a[1], a[2], a[3]};
    float tau = 0.0f;
    float v[3];

    slarfg_(&reflector_size, &reflector[0], &reflector[1], &one, &tau);

    *expected_beta = reflector[0];
    *expected_tau = tau;
    expected_v_tail[0] = reflector[1];
    expected_v_tail[1] = reflector[2];
    v[0] = 1.0f;
    v[1] = reflector[1];
    v[2] = reflector[2];

    for (int row = 0; row < 4; ++row) {
        float sum = 0.0f;

        for (int j = 0; j < 3; ++j) {
            sum += a[row + ((j + 1) * lda)] * v[j];
        }

        expected_y[row] = tau * sum;
    }
}

static void test_slahrd_nb1_reflector_case(void) {
    TEST_CASE("nb=1 Hessenberg reduction matches reflector construction");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 4;
        int ldt = 1;
        int ldy = 4;
        int info = -1;
        float a[16] = {
            4.0f, 3.0f, -1.0f, 2.0f, 1.0f, 5.0f, 2.0f, -1.0f, -2.0f, 0.0f, 3.0f, 4.0f, 0.5f, -1.0f, 1.0f, 2.0f,
        };
        float original_a[16];
        float tau[1] = {-9.0f};
        float t[1] = {-7.0f};
        float y[4] = {-5.0f, -4.0f, -3.0f, -2.0f};
        float expected_beta = 0.0f;
        float expected_tau = 0.0f;
        float expected_v_tail[2] = {0.0f, 0.0f};
        float expected_y[4] = {0.0f, 0.0f, 0.0f, 0.0f};

        for (int i = 0; i < 16; ++i) {
            original_a[i] = a[i];
        }

        compute_expected_nb1(original_a, lda, &expected_beta, &expected_tau, expected_v_tail, expected_y);
        slahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy, &info);

        ASSERT_EQ_INT(0, info, "slahrd info");
        ASSERT_EQ_FLT(tau[0], expected_tau, 1.0e-6f, "tau matches reflector");
        ASSERT_EQ_FLT(t[0], expected_tau, 1.0e-6f, "T(1,1) equals tau");
        ASSERT_EQ_FLT(a[0], original_a[0], 1.0e-6f, "entry above panel unchanged");
        ASSERT_EQ_FLT(a[1], expected_beta, 1.0e-6f, "panel beta stored on first subdiagonal");
        ASSERT_EQ_FLT(a[2], expected_v_tail[0], 1.0e-6f, "first reflector tail entry stored");
        ASSERT_EQ_FLT(a[3], expected_v_tail[1], 1.0e-6f, "second reflector tail entry stored");

        for (int row = 0; row < 4; ++row) {
            ASSERT_EQ_FLT(y[row], expected_y[row], 1.0e-5f, "Y column matches A*V*tau");
        }

        for (int idx = 4; idx < 16; ++idx) {
            ASSERT_EQ_FLT(a[idx], original_a[idx], 1.0e-6f, "trailing matrix unchanged for nb=1 panel");
        }
    }
}

static void test_slahrd_invalid_lda(void) {
    TEST_CASE("invalid leading dimension reports argument 5");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 3;
        int ldt = 1;
        int ldy = 4;
        int info = 0;
        float a[12] = {0.0f};
        float tau[1] = {1.0f};
        float t[1] = {2.0f};
        float y[4] = {3.0f, 4.0f, 5.0f, 6.0f};

        slahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy, &info);

        ASSERT_EQ_INT(-5, info, "invalid lda info");
        ASSERT_EQ_FLT(tau[0], 1.0f, 1.0e-7f, "tau untouched on invalid lda");
    }
}

static void test_slahrd_invalid_ldy(void) {
    TEST_CASE("invalid Y leading dimension reports argument 10");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 4;
        int ldt = 1;
        int ldy = 3;
        int info = 0;
        float a[16] = {0.0f};
        float tau[1] = {1.0f};
        float t[1] = {2.0f};
        float y[3] = {3.0f, 4.0f, 5.0f};

        slahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy, &info);

        ASSERT_EQ_INT(-10, info, "invalid ldy info");
        ASSERT_EQ_FLT(t[0], 2.0f, 1.0e-7f, "T untouched on invalid ldy");
    }
}

static void test_slahrd_nb_zero_quick_return(void) {
    TEST_CASE("nb=0 quick return leaves outputs unchanged");
    {
        int n = 4;
        int k = 1;
        int nb = 0;
        int lda = 4;
        int ldt = 1;
        int ldy = 4;
        int info = -1;
        float a[16] = {
            1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 16.0f,
        };
        float tau[1] = {7.0f};
        float t[1] = {8.0f};
        float y[4] = {9.0f, 10.0f, 11.0f, 12.0f};

        slahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy, &info);

        ASSERT_EQ_INT(0, info, "nb=0 info");
        ASSERT_EQ_FLT(tau[0], 7.0f, 1.0e-7f, "tau unchanged on quick return");
        ASSERT_EQ_FLT(t[0], 8.0f, 1.0e-7f, "T unchanged on quick return");
        ASSERT_EQ_FLT(y[0], 9.0f, 1.0e-7f, "Y unchanged on quick return");
        ASSERT_EQ_FLT(a[0], 1.0f, 1.0e-7f, "A unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("slahrd_ basic");
    test_slahrd_nb1_reflector_case();
    test_slahrd_invalid_lda();
    test_slahrd_invalid_ldy();
    test_slahrd_nb_zero_quick_return();
    print_test_summary("slahrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
