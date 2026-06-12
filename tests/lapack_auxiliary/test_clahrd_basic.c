/* Test for clahrd_ */
#include "../test_common.h"

extern void clahrd_(int *n, int *k, int *nb, float _Complex *a, int *lda, float _Complex *tau, float _Complex *t,
                    int *ldt, float _Complex *y, int *ldy);
extern void clarfg_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx, float _Complex *tau);

static float _Complex make_cf(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static float cf_abs(float _Complex value) {
    return cabsf(value);
}

static void compute_expected_nb1(const float _Complex *a, int lda, float _Complex *expected_beta,
                                 float _Complex *expected_tau, float _Complex *expected_v_tail,
                                 float _Complex *expected_y) {
    const int one = 1;
    const int reflector_size = 3;
    float _Complex reflector[3] = {a[1], a[2], a[3]};
    float _Complex tau = make_cf(0.0F, 0.0F);
    float _Complex v[3];

    clarfg_(&reflector_size, &reflector[0], &reflector[1], &one, &tau);

    *expected_beta = reflector[0];
    *expected_tau = tau;
    expected_v_tail[0] = reflector[1];
    expected_v_tail[1] = reflector[2];
    v[0] = make_cf(1.0F, 0.0F);
    v[1] = reflector[1];
    v[2] = reflector[2];

    for (int row = 0; row < 4; ++row) {
        float _Complex sum = make_cf(0.0F, 0.0F);

        for (int j = 0; j < 3; ++j) {
            sum += a[row + ((j + 1) * lda)] * v[j];
        }

        expected_y[row] = tau * sum;
    }
}

static void test_clahrd_nb1_reflector_case(void) {
    TEST_CASE("nb=1 Hessenberg reduction matches complex reflector construction");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 4;
        int ldt = 1;
        int ldy = 4;
        float _Complex a[16] = {
            make_cf(4.0F, -1.0F), make_cf(3.0F, 2.0F),  make_cf(-1.0F, 0.5F), make_cf(2.0F, -0.25F),
            make_cf(1.0F, 1.0F),  make_cf(5.0F, -2.0F), make_cf(2.0F, 0.75F), make_cf(-1.0F, 0.5F),
            make_cf(-2.0F, 0.0F), make_cf(0.0F, 1.0F),  make_cf(3.0F, -1.0F), make_cf(4.0F, 0.0F),
            make_cf(0.5F, -0.5F), make_cf(-1.0F, 0.0F), make_cf(1.0F, 2.0F),  make_cf(2.0F, 1.0F),
        };
        float _Complex original_a[16];
        float _Complex tau[1] = {make_cf(-9.0F, 1.0F)};
        float _Complex t[1] = {make_cf(-7.0F, 2.0F)};
        float _Complex y[4] = {make_cf(-5.0F, 0.0F), make_cf(-4.0F, 1.0F), make_cf(-3.0F, -1.0F), make_cf(-2.0F, 0.5F)};
        float _Complex expected_beta = make_cf(0.0F, 0.0F);
        float _Complex expected_tau = make_cf(0.0F, 0.0F);
        float _Complex expected_v_tail[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex expected_y[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F),
                                        make_cf(0.0F, 0.0F)};

        for (int i = 0; i < 16; ++i) {
            original_a[i] = a[i];
        }

        compute_expected_nb1(original_a, lda, &expected_beta, &expected_tau, expected_v_tail, expected_y);
        clahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy);

        ASSERT_EQ_FLT(cf_abs(tau[0] - expected_tau), 0.0F, 1.0e-5F, "tau matches reflector");
        ASSERT_EQ_FLT(cf_abs(t[0] - expected_tau), 0.0F, 1.0e-5F, "T(1,1) equals tau");
        ASSERT_EQ_FLT(cf_abs(a[0] - original_a[0]), 0.0F, 1.0e-6F, "entry above panel unchanged");
        ASSERT_EQ_FLT(cf_abs(a[1] - expected_beta), 0.0F, 1.0e-5F, "panel beta stored on first subdiagonal");
        ASSERT_EQ_FLT(cf_abs(a[2] - expected_v_tail[0]), 0.0F, 1.0e-5F, "first reflector tail entry stored");
        ASSERT_EQ_FLT(cf_abs(a[3] - expected_v_tail[1]), 0.0F, 1.0e-5F, "second reflector tail entry stored");

        for (int row = 0; row < 4; ++row) {
            ASSERT_EQ_FLT(cf_abs(y[row] - expected_y[row]), 0.0F, 1.0e-4F, "Y column matches A*V*tau");
        }

        for (int idx = 4; idx < 16; ++idx) {
            ASSERT_EQ_FLT(cf_abs(a[idx] - original_a[idx]), 0.0F, 1.0e-6F, "trailing matrix unchanged for nb=1 panel");
        }
    }
}

static void test_clahrd_invalid_lda_noop(void) {
    TEST_CASE("invalid leading dimension leaves outputs unchanged");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 3;
        int ldt = 1;
        int ldy = 4;
        float _Complex a[12] = {make_cf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(1.0F, -1.0F)};
        float _Complex t[1] = {make_cf(2.0F, 1.0F)};
        float _Complex y[4] = {make_cf(3.0F, 0.0F), make_cf(4.0F, 0.0F), make_cf(5.0F, 0.0F), make_cf(6.0F, 0.0F)};

        clahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy);

        ASSERT_EQ_FLT(cf_abs(tau[0] - make_cf(1.0F, -1.0F)), 0.0F, 1.0e-6F, "tau unchanged on invalid lda");
        ASSERT_EQ_FLT(cf_abs(t[0] - make_cf(2.0F, 1.0F)), 0.0F, 1.0e-6F, "T unchanged on invalid lda");
    }
}

static void test_clahrd_nb_zero_quick_return(void) {
    TEST_CASE("nb=0 quick return leaves outputs unchanged");
    {
        int n = 4;
        int k = 1;
        int nb = 0;
        int lda = 4;
        int ldt = 1;
        int ldy = 4;
        float _Complex a[16] = {make_cf(1.0F, 0.0F)};
        float _Complex tau[1] = {make_cf(7.0F, 0.0F)};
        float _Complex t[1] = {make_cf(8.0F, 0.0F)};
        float _Complex y[4] = {make_cf(9.0F, 0.0F), make_cf(10.0F, 0.0F), make_cf(11.0F, 0.0F), make_cf(12.0F, 0.0F)};

        clahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy);

        ASSERT_EQ_FLT(cf_abs(tau[0] - make_cf(7.0F, 0.0F)), 0.0F, 1.0e-6F, "tau unchanged on quick return");
        ASSERT_EQ_FLT(cf_abs(t[0] - make_cf(8.0F, 0.0F)), 0.0F, 1.0e-6F, "T unchanged on quick return");
        ASSERT_EQ_FLT(cf_abs(y[0] - make_cf(9.0F, 0.0F)), 0.0F, 1.0e-6F, "Y unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("clahrd_ basic");
    test_clahrd_nb1_reflector_case();
    test_clahrd_invalid_lda_noop();
    test_clahrd_nb_zero_quick_return();
    print_test_summary("clahrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
