/* Test for zlahrd_ */
#include "../test_common.h"

extern void zlahrd_(int *n, int *k, int *nb, double _Complex *a, int *lda, double _Complex *tau, double _Complex *t,
                    int *ldt, double _Complex *y, int *ldy);
extern void zlarfg_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx, double _Complex *tau);

static double _Complex make_zc(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double zc_abs(double _Complex value) {
    return cabs(value);
}

static void compute_expected_nb1(const double _Complex *a, int lda, double _Complex *expected_beta,
                                 double _Complex *expected_tau, double _Complex *expected_v_tail,
                                 double _Complex *expected_y) {
    const int one = 1;
    const int reflector_size = 3;
    double _Complex reflector[3] = {a[1], a[2], a[3]};
    double _Complex tau = make_zc(0.0, 0.0);
    double _Complex v[3];

    zlarfg_(&reflector_size, &reflector[0], &reflector[1], &one, &tau);

    *expected_beta = reflector[0];
    *expected_tau = tau;
    expected_v_tail[0] = reflector[1];
    expected_v_tail[1] = reflector[2];
    v[0] = make_zc(1.0, 0.0);
    v[1] = reflector[1];
    v[2] = reflector[2];

    for (int row = 0; row < 4; ++row) {
        double _Complex sum = make_zc(0.0, 0.0);

        for (int j = 0; j < 3; ++j) {
            sum += a[row + ((j + 1) * lda)] * v[j];
        }

        expected_y[row] = tau * sum;
    }
}

static void test_zlahrd_nb1_reflector_case(void) {
    TEST_CASE("nb=1 Hessenberg reduction matches complex double reflector construction");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 4;
        int ldt = 1;
        int ldy = 4;
        double _Complex a[16] = {
            make_zc(4.0, -1.0), make_zc(3.0, 2.0),  make_zc(-1.0, 0.5), make_zc(2.0, -0.25),
            make_zc(1.0, 1.0),  make_zc(5.0, -2.0), make_zc(2.0, 0.75), make_zc(-1.0, 0.5),
            make_zc(-2.0, 0.0), make_zc(0.0, 1.0),  make_zc(3.0, -1.0), make_zc(4.0, 0.0),
            make_zc(0.5, -0.5), make_zc(-1.0, 0.0), make_zc(1.0, 2.0),  make_zc(2.0, 1.0),
        };
        double _Complex original_a[16];
        double _Complex tau[1] = {make_zc(-9.0, 1.0)};
        double _Complex t[1] = {make_zc(-7.0, 2.0)};
        double _Complex y[4] = {make_zc(-5.0, 0.0), make_zc(-4.0, 1.0), make_zc(-3.0, -1.0), make_zc(-2.0, 0.5)};
        double _Complex expected_beta = make_zc(0.0, 0.0);
        double _Complex expected_tau = make_zc(0.0, 0.0);
        double _Complex expected_v_tail[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex expected_y[4] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0)};

        for (int i = 0; i < 16; ++i) {
            original_a[i] = a[i];
        }

        compute_expected_nb1(original_a, lda, &expected_beta, &expected_tau, expected_v_tail, expected_y);
        zlahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy);

        ASSERT_EQ_DBL(zc_abs(tau[0] - expected_tau), 0.0, 1.0e-12, "tau matches reflector");
        ASSERT_EQ_DBL(zc_abs(t[0] - expected_tau), 0.0, 1.0e-12, "T(1,1) equals tau");
        ASSERT_EQ_DBL(zc_abs(a[0] - original_a[0]), 0.0, 1.0e-12, "entry above panel unchanged");
        ASSERT_EQ_DBL(zc_abs(a[1] - expected_beta), 0.0, 1.0e-12, "panel beta stored on first subdiagonal");
        ASSERT_EQ_DBL(zc_abs(a[2] - expected_v_tail[0]), 0.0, 1.0e-12, "first reflector tail entry stored");
        ASSERT_EQ_DBL(zc_abs(a[3] - expected_v_tail[1]), 0.0, 1.0e-12, "second reflector tail entry stored");

        for (int row = 0; row < 4; ++row) {
            ASSERT_EQ_DBL(zc_abs(y[row] - expected_y[row]), 0.0, 1.0e-11, "Y column matches A*V*tau");
        }

        for (int idx = 4; idx < 16; ++idx) {
            ASSERT_EQ_DBL(zc_abs(a[idx] - original_a[idx]), 0.0, 1.0e-12, "trailing matrix unchanged for nb=1 panel");
        }
    }
}

static void test_zlahrd_invalid_lda_noop(void) {
    TEST_CASE("invalid leading dimension leaves outputs unchanged");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 3;
        int ldt = 1;
        int ldy = 4;
        double _Complex a[12] = {make_zc(0.0, 0.0)};
        double _Complex tau[1] = {make_zc(1.0, -1.0)};
        double _Complex t[1] = {make_zc(2.0, 1.0)};
        double _Complex y[4] = {make_zc(3.0, 0.0), make_zc(4.0, 0.0), make_zc(5.0, 0.0), make_zc(6.0, 0.0)};

        zlahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy);

        ASSERT_EQ_DBL(zc_abs(tau[0] - make_zc(1.0, -1.0)), 0.0, 1.0e-12, "tau unchanged on invalid lda");
        ASSERT_EQ_DBL(zc_abs(t[0] - make_zc(2.0, 1.0)), 0.0, 1.0e-12, "T unchanged on invalid lda");
    }
}

static void test_zlahrd_nb_zero_quick_return(void) {
    TEST_CASE("nb=0 quick return leaves outputs unchanged");
    {
        int n = 4;
        int k = 1;
        int nb = 0;
        int lda = 4;
        int ldt = 1;
        int ldy = 4;
        double _Complex a[16] = {make_zc(1.0, 0.0)};
        double _Complex tau[1] = {make_zc(7.0, 0.0)};
        double _Complex t[1] = {make_zc(8.0, 0.0)};
        double _Complex y[4] = {make_zc(9.0, 0.0), make_zc(10.0, 0.0), make_zc(11.0, 0.0), make_zc(12.0, 0.0)};

        zlahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy);

        ASSERT_EQ_DBL(zc_abs(tau[0] - make_zc(7.0, 0.0)), 0.0, 1.0e-12, "tau unchanged on quick return");
        ASSERT_EQ_DBL(zc_abs(t[0] - make_zc(8.0, 0.0)), 0.0, 1.0e-12, "T unchanged on quick return");
        ASSERT_EQ_DBL(zc_abs(y[0] - make_zc(9.0, 0.0)), 0.0, 1.0e-12, "Y unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("zlahrd_ basic");
    test_zlahrd_nb1_reflector_case();
    test_zlahrd_invalid_lda_noop();
    test_zlahrd_nb_zero_quick_return();
    print_test_summary("zlahrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
