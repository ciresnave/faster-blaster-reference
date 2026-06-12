/* Test for dlahrd_ */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahrd_(int *n, int *k, int *nb, double *a, int *lda, double *tau, double *t, int *ldt, double *y, int *ldy,
                    int *info);
extern void dlarfg_(const int *n, double *alpha, double *x, const int *incx, double *tau);

static void compute_expected_nb1(const double *a, int lda, double *expected_beta, double *expected_tau,
                                 double *expected_v_tail, double *expected_y) {
    const int one = 1;
    const int reflector_size = 3;
    double reflector[3] = {a[1], a[2], a[3]};
    double tau = 0.0;
    double v[3];

    dlarfg_(&reflector_size, &reflector[0], &reflector[1], &one, &tau);

    *expected_beta = reflector[0];
    *expected_tau = tau;
    expected_v_tail[0] = reflector[1];
    expected_v_tail[1] = reflector[2];
    v[0] = 1.0;
    v[1] = reflector[1];
    v[2] = reflector[2];

    for (int row = 0; row < 4; ++row) {
        double sum = 0.0;

        for (int j = 0; j < 3; ++j) {
            sum += a[row + ((j + 1) * lda)] * v[j];
        }

        expected_y[row] = tau * sum;
    }
}

static void test_dlahrd_nb1_reflector_case(void) {
    TEST_CASE("nb=1 Hessenberg reduction matches reflector construction");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 4;
        int ldt = 1;
        int ldy = 4;
        int info = -1;
        double a[16] = {
            4.0, 3.0, -1.0, 2.0, 1.0, 5.0, 2.0, -1.0, -2.0, 0.0, 3.0, 4.0, 0.5, -1.0, 1.0, 2.0,
        };
        double original_a[16];
        double tau[1] = {-9.0};
        double t[1] = {-7.0};
        double y[4] = {-5.0, -4.0, -3.0, -2.0};
        double expected_beta = 0.0;
        double expected_tau = 0.0;
        double expected_v_tail[2] = {0.0, 0.0};
        double expected_y[4] = {0.0, 0.0, 0.0, 0.0};

        for (int i = 0; i < 16; ++i) {
            original_a[i] = a[i];
        }

        compute_expected_nb1(original_a, lda, &expected_beta, &expected_tau, expected_v_tail, expected_y);
        dlahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy, &info);

        ASSERT_EQ_INT(0, info, "dlahrd info");
        ASSERT_EQ_DBL(tau[0], expected_tau, 1.0e-12, "tau matches reflector");
        ASSERT_EQ_DBL(t[0], expected_tau, 1.0e-12, "T(1,1) equals tau");
        ASSERT_EQ_DBL(a[0], original_a[0], 1.0e-12, "entry above panel unchanged");
        ASSERT_EQ_DBL(a[1], expected_beta, 1.0e-12, "panel beta stored on first subdiagonal");
        ASSERT_EQ_DBL(a[2], expected_v_tail[0], 1.0e-12, "first reflector tail entry stored");
        ASSERT_EQ_DBL(a[3], expected_v_tail[1], 1.0e-12, "second reflector tail entry stored");

        for (int row = 0; row < 4; ++row) {
            ASSERT_EQ_DBL(y[row], expected_y[row], 1.0e-11, "Y column matches A*V*tau");
        }

        for (int idx = 4; idx < 16; ++idx) {
            ASSERT_EQ_DBL(a[idx], original_a[idx], 1.0e-12, "trailing matrix unchanged for nb=1 panel");
        }
    }
}

static void test_dlahrd_invalid_lda(void) {
    TEST_CASE("invalid leading dimension reports argument 5");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 3;
        int ldt = 1;
        int ldy = 4;
        int info = 0;
        double a[12] = {0.0};
        double tau[1] = {1.0};
        double t[1] = {2.0};
        double y[4] = {3.0, 4.0, 5.0, 6.0};

        dlahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy, &info);

        ASSERT_EQ_INT(-5, info, "invalid lda info");
        ASSERT_EQ_DBL(tau[0], 1.0, 1.0e-12, "tau untouched on invalid lda");
    }
}

static void test_dlahrd_invalid_ldy(void) {
    TEST_CASE("invalid Y leading dimension reports argument 10");
    {
        int n = 4;
        int k = 1;
        int nb = 1;
        int lda = 4;
        int ldt = 1;
        int ldy = 3;
        int info = 0;
        double a[16] = {0.0};
        double tau[1] = {1.0};
        double t[1] = {2.0};
        double y[3] = {3.0, 4.0, 5.0};

        dlahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy, &info);

        ASSERT_EQ_INT(-10, info, "invalid ldy info");
        ASSERT_EQ_DBL(t[0], 2.0, 1.0e-12, "T untouched on invalid ldy");
    }
}

static void test_dlahrd_nb_zero_quick_return(void) {
    TEST_CASE("nb=0 quick return leaves outputs unchanged");
    {
        int n = 4;
        int k = 1;
        int nb = 0;
        int lda = 4;
        int ldt = 1;
        int ldy = 4;
        int info = -1;
        double a[16] = {
            1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0,
        };
        double tau[1] = {7.0};
        double t[1] = {8.0};
        double y[4] = {9.0, 10.0, 11.0, 12.0};

        dlahrd_(&n, &k, &nb, a, &lda, tau, t, &ldt, y, &ldy, &info);

        ASSERT_EQ_INT(0, info, "nb=0 info");
        ASSERT_EQ_DBL(tau[0], 7.0, 1.0e-12, "tau unchanged on quick return");
        ASSERT_EQ_DBL(t[0], 8.0, 1.0e-12, "T unchanged on quick return");
        ASSERT_EQ_DBL(y[0], 9.0, 1.0e-12, "Y unchanged on quick return");
        ASSERT_EQ_DBL(a[0], 1.0, 1.0e-12, "A unchanged on quick return");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("dlahrd_ basic");
    test_dlahrd_nb1_reflector_case();
    test_dlahrd_invalid_lda();
    test_dlahrd_invalid_ldy();
    test_dlahrd_nb_zero_quick_return();
    print_test_summary("dlahrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
