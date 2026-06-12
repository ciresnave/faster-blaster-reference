/* Tests for zlatrd_ */
#include "../blas_ref_bridges.h"
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>


#define MAT(a, row, col, lda) ((a)[(row) + ((col) * (lda))])
#define WMAT(w, row, col, ldw) ((w)[(row) + ((col) * (ldw))])

static void compute_expected_lower_nb1(double _Complex *a, int lda, double *e, double _Complex *tau, double _Complex *w,
                                       int ldw) {
    const double _Complex zero = cset(0.0, 0.0);
    const double _Complex one = cset(1.0, 0.0);
    const double _Complex half = cset(0.5, 0.0);
    const int inc1 = 1;
    int reflector_n = 2;
    double _Complex alpha = MAT(a, 1, 0, lda);

    MAT(a, 0, 0, lda) = cset(creal(MAT(a, 0, 0, lda)), 0.0);
    zlarfg_(&reflector_n, &alpha, &MAT(a, 2, 0, lda), &inc1, &tau[0]);
    e[0] = creal(alpha);
    MAT(a, 1, 0, lda) = one;

    zhemv_ref('L', 2, one, &MAT(a, 1, 1, lda), lda, &MAT(a, 1, 0, lda), inc1, zero, &WMAT(w, 1, 0, ldw), inc1);
    zscal_ref(2, tau[0], &WMAT(w, 1, 0, ldw), inc1);

    double _Complex work_alpha = -half * tau[0] * zdotc_ref(2, &WMAT(w, 1, 0, ldw), inc1, &MAT(a, 1, 0, lda), inc1);
    zaxpy_ref(2, work_alpha, &MAT(a, 1, 0, lda), inc1, &WMAT(w, 1, 0, ldw), inc1);
}

static void compute_expected_upper_nb1(double _Complex *a, int lda, double *e, double _Complex *tau, double _Complex *w,
                                       int ldw) {
    const double _Complex zero = cset(0.0, 0.0);
    const double _Complex one = cset(1.0, 0.0);
    const double _Complex half = cset(0.5, 0.0);
    const int inc1 = 1;
    int reflector_n = 2;
    double _Complex alpha = MAT(a, 1, 2, lda);

    zlarfg_(&reflector_n, &alpha, &MAT(a, 0, 2, lda), &inc1, &tau[1]);
    e[1] = creal(alpha);
    MAT(a, 1, 2, lda) = one;

    zhemv_ref('U', 2, one, a, lda, &MAT(a, 0, 2, lda), inc1, zero, &WMAT(w, 0, 0, ldw), inc1);
    zscal_ref(2, tau[1], &WMAT(w, 0, 0, ldw), inc1);

    double _Complex work_alpha = -half * tau[1] * zdotc_ref(2, &WMAT(w, 0, 0, ldw), inc1, &MAT(a, 0, 2, lda), inc1);
    zaxpy_ref(2, work_alpha, &MAT(a, 0, 2, lda), inc1, &WMAT(w, 0, 0, ldw), inc1);
}

static void test_zlatrd_lower_single_panel(void) {
    TEST_SUITE("zlatrd_ basic");
    TEST_CASE("Reduces the first column of a 3x3 Hermitian matrix");
    {
        char uplo = 'L';
        int n = 3;
        int nb = 1;
        int lda = 3;
        int ldw = 3;
        double _Complex a[9] = {cset(4.0, 2.0), cset(1.0, 2.0), cset(2.0, -1.0), cset(1.0, -2.0), cset(5.0, 0.0),
                                cset(3.0, 1.0), cset(2.0, 1.0), cset(3.0, -1.0), cset(6.0, 0.0)};
        double _Complex expected_a[9];
        double e[2] = {0.0, 77.0};
        double expected_e[2] = {0.0, 77.0};
        double _Complex tau[2] = {cset(0.0, 0.0), cset(66.0, -1.0)};
        double _Complex expected_tau[2] = {cset(0.0, 0.0), cset(66.0, -1.0)};
        double _Complex w[9] = {cset(0.0, 0.0)};
        double _Complex expected_w[9] = {cset(0.0, 0.0)};

        memcpy(expected_a, a, sizeof(a));
        compute_expected_lower_nb1(expected_a, lda, expected_e, expected_tau, expected_w, ldw);

        zlatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_DBL(cabs(MAT(a, 0, 0, lda) - MAT(expected_a, 0, 0, lda)), 0.0, 1.0e-12,
                      "zlatrd_ realifies the leading diagonal entry");
        ASSERT_EQ_DBL(e[0], expected_e[0], 1.0e-12, "zlatrd_ stores the first subdiagonal in E");
        ASSERT_EQ_DBL(cabs(tau[0] - expected_tau[0]), 0.0, 1.0e-12,
                      "zlatrd_ stores the reflector scalar for the first panel");
        ASSERT_EQ_DBL(cabs(MAT(a, 1, 0, lda) - cset(1.0, 0.0)), 0.0, 0.0,
                      "zlatrd_ writes the Householder head below the diagonal");
        ASSERT_EQ_DBL(cabs(MAT(a, 2, 0, lda) - MAT(expected_a, 2, 0, lda)), 0.0, 1.0e-12,
                      "zlatrd_ stores the reflector tail in the first column");
        ASSERT_EQ_DBL(cabs(WMAT(w, 1, 0, ldw) - WMAT(expected_w, 1, 0, ldw)), 0.0, 1.0e-12,
                      "zlatrd_ computes the first complex W panel entry");
        ASSERT_EQ_DBL(cabs(WMAT(w, 2, 0, ldw) - WMAT(expected_w, 2, 0, ldw)), 0.0, 1.0e-12,
                      "zlatrd_ computes the second complex W panel entry");
        ASSERT_EQ_DBL(e[1], 77.0, 0.0, "zlatrd_ leaves untouched E entries unchanged");
        ASSERT_EQ_DBL(cabs(tau[1] - cset(66.0, -1.0)), 0.0, 0.0, "zlatrd_ leaves untouched TAU entries unchanged");
    }
}

static void test_zlatrd_upper_single_panel(void) {
    TEST_CASE("Reduces the last column of a 3x3 Hermitian matrix");
    {
        char uplo = 'U';
        int n = 3;
        int nb = 1;
        int lda = 3;
        int ldw = 3;
        double _Complex a[9] = {cset(4.0, 0.0),  cset(2.0, -0.5), cset(2.0, -1.0), cset(2.0, 0.5), cset(5.0, 0.0),
                                cset(1.0, -1.0), cset(2.0, 1.0),  cset(1.0, 1.0),  cset(6.0, 3.0)};
        double _Complex expected_a[9];
        double e[2] = {88.0, 0.0};
        double expected_e[2] = {88.0, 0.0};
        double _Complex tau[2] = {cset(99.0, 2.0), cset(0.0, 0.0)};
        double _Complex expected_tau[2] = {cset(99.0, 2.0), cset(0.0, 0.0)};
        double _Complex w[9] = {cset(0.0, 0.0)};
        double _Complex expected_w[9] = {cset(0.0, 0.0)};

        memcpy(expected_a, a, sizeof(a));
        compute_expected_upper_nb1(expected_a, lda, expected_e, expected_tau, expected_w, ldw);

        zlatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_DBL(e[1], expected_e[1], 1.0e-12, "zlatrd_ stores the final superdiagonal in E");
        ASSERT_EQ_DBL(cabs(tau[1] - expected_tau[1]), 0.0, 1.0e-12,
                      "zlatrd_ stores the reflector scalar for the upper panel");
        ASSERT_EQ_DBL(cabs(MAT(a, 1, 2, lda) - cset(1.0, 0.0)), 0.0, 0.0,
                      "zlatrd_ writes the Householder head above the diagonal");
        ASSERT_EQ_DBL(cabs(MAT(a, 0, 2, lda) - MAT(expected_a, 0, 2, lda)), 0.0, 1.0e-12,
                      "zlatrd_ stores the reflector tail in the last column");
        ASSERT_EQ_DBL(cabs(WMAT(w, 0, 0, ldw) - WMAT(expected_w, 0, 0, ldw)), 0.0, 1.0e-12,
                      "zlatrd_ computes the first upper-panel W entry");
        ASSERT_EQ_DBL(cabs(WMAT(w, 1, 0, ldw) - WMAT(expected_w, 1, 0, ldw)), 0.0, 1.0e-12,
                      "zlatrd_ computes the second upper-panel W entry");
        ASSERT_EQ_DBL(e[0], 88.0, 0.0, "zlatrd_ leaves unrelated E entries unchanged in upper mode");
        ASSERT_EQ_DBL(cabs(tau[0] - cset(99.0, 2.0)), 0.0, 0.0, "zlatrd_ leaves untouched TAU entries unchanged");
    }
}

static void test_zlatrd_quick_return_for_zero_nb(void) {
    TEST_CASE("NB=0 leaves all outputs unchanged");
    {
        char uplo = 'L';
        int n = 3;
        int nb = 0;
        int lda = 3;
        int ldw = 3;
        double _Complex a[9] = {cset(4.0, 2.0), cset(1.0, 2.0), cset(2.0, -1.0), cset(1.0, -2.0), cset(5.0, 0.0),
                                cset(3.0, 1.0), cset(2.0, 1.0), cset(3.0, -1.0), cset(6.0, 0.0)};
        double _Complex original_a[9];
        double e[2] = {7.0, 8.0};
        double _Complex tau[2] = {cset(9.0, 1.0), cset(10.0, -1.0)};
        double _Complex w[9] = {cset(0.0, 0.0), cset(1.0, 0.0), cset(2.0, 0.0), cset(3.0, 0.0), cset(4.0, 0.0),
                                cset(5.0, 0.0), cset(6.0, 0.0), cset(7.0, 0.0), cset(8.0, 0.0)};
        double _Complex original_w[9];

        memcpy(original_a, a, sizeof(a));
        memcpy(original_w, w, sizeof(w));

        zlatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_DBL(cabs(MAT(a, 2, 0, lda) - MAT(original_a, 2, 0, lda)), 0.0, 0.0,
                      "zlatrd_ leaves A unchanged on NB=0");
        ASSERT_EQ_DBL(e[0], 7.0, 0.0, "zlatrd_ leaves E unchanged on NB=0");
        ASSERT_EQ_DBL(cabs(tau[1] - cset(10.0, -1.0)), 0.0, 0.0, "zlatrd_ leaves TAU unchanged on NB=0");
        ASSERT_EQ_DBL(cabs(WMAT(w, 2, 2, ldw) - WMAT(original_w, 2, 2, ldw)), 0.0, 0.0,
                      "zlatrd_ leaves W unchanged on NB=0");
    }
}

int main(void) {
    srand(42);
    test_zlatrd_lower_single_panel();
    test_zlatrd_upper_single_panel();
    test_zlatrd_quick_return_for_zero_nb();
    print_test_summary("zlatrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
