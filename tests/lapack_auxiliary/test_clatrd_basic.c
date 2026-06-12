/* Tests for clatrd_ */
#include "../blas_ref_bridges.h"
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>


#define MAT(a, row, col, lda) ((a)[(row) + ((col) * (lda))])
#define WMAT(w, row, col, ldw) ((w)[(row) + ((col) * (ldw))])

static void compute_expected_lower_nb1(float _Complex *a, int lda, float *e, float _Complex *tau, float _Complex *w,
                                       int ldw) {
    const float _Complex zero = csetf(0.0F, 0.0F);
    const float _Complex one = csetf(1.0F, 0.0F);
    const float _Complex half = csetf(0.5F, 0.0F);
    const int inc1 = 1;
    int reflector_n = 2;
    float _Complex alpha = MAT(a, 1, 0, lda);

    MAT(a, 0, 0, lda) = csetf(crealf(MAT(a, 0, 0, lda)), 0.0F);
    clarfg_(&reflector_n, &alpha, &MAT(a, 2, 0, lda), &inc1, &tau[0]);
    e[0] = crealf(alpha);
    MAT(a, 1, 0, lda) = one;

    chemv_ref('L', 2, one, &MAT(a, 1, 1, lda), lda, &MAT(a, 1, 0, lda), inc1, zero, &WMAT(w, 1, 0, ldw), inc1);
    cscal_ref(2, tau[0], &WMAT(w, 1, 0, ldw), inc1);

    float _Complex work_alpha = -half * tau[0] * cdotc_ref(2, &WMAT(w, 1, 0, ldw), inc1, &MAT(a, 1, 0, lda), inc1);
    caxpy_ref(2, work_alpha, &MAT(a, 1, 0, lda), inc1, &WMAT(w, 1, 0, ldw), inc1);
}

static void compute_expected_upper_nb1(float _Complex *a, int lda, float *e, float _Complex *tau, float _Complex *w,
                                       int ldw) {
    const float _Complex zero = csetf(0.0F, 0.0F);
    const float _Complex one = csetf(1.0F, 0.0F);
    const float _Complex half = csetf(0.5F, 0.0F);
    const int inc1 = 1;
    int reflector_n = 2;
    float _Complex alpha = MAT(a, 1, 2, lda);

    clarfg_(&reflector_n, &alpha, &MAT(a, 0, 2, lda), &inc1, &tau[1]);
    e[1] = crealf(alpha);
    MAT(a, 1, 2, lda) = one;

    chemv_ref('U', 2, one, a, lda, &MAT(a, 0, 2, lda), inc1, zero, &WMAT(w, 0, 0, ldw), inc1);
    cscal_ref(2, tau[1], &WMAT(w, 0, 0, ldw), inc1);

    float _Complex work_alpha = -half * tau[1] * cdotc_ref(2, &WMAT(w, 0, 0, ldw), inc1, &MAT(a, 0, 2, lda), inc1);
    caxpy_ref(2, work_alpha, &MAT(a, 0, 2, lda), inc1, &WMAT(w, 0, 0, ldw), inc1);
}

static void test_clatrd_lower_single_panel(void) {
    TEST_SUITE("clatrd_ basic");
    TEST_CASE("Reduces the first column of a 3x3 Hermitian matrix");
    {
        char uplo = 'L';
        int n = 3;
        int nb = 1;
        int lda = 3;
        int ldw = 3;
        float _Complex a[9] = {csetf(4.0F, 2.0F),  csetf(1.0F, 2.0F),  csetf(2.0F, -1.0F),
                               csetf(1.0F, -2.0F), csetf(5.0F, 0.0F),  csetf(3.0F, 1.0F),
                               csetf(2.0F, 1.0F),  csetf(3.0F, -1.0F), csetf(6.0F, 0.0F)};
        float _Complex expected_a[9];
        float e[2] = {0.0F, 77.0F};
        float expected_e[2] = {0.0F, 77.0F};
        float _Complex tau[2] = {csetf(0.0F, 0.0F), csetf(66.0F, -1.0F)};
        float _Complex expected_tau[2] = {csetf(0.0F, 0.0F), csetf(66.0F, -1.0F)};
        float _Complex w[9] = {csetf(0.0F, 0.0F)};
        float _Complex expected_w[9] = {csetf(0.0F, 0.0F)};

        memcpy(expected_a, a, sizeof(a));
        compute_expected_lower_nb1(expected_a, lda, expected_e, expected_tau, expected_w, ldw);

        clatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_FLT(cabsf(MAT(a, 0, 0, lda) - MAT(expected_a, 0, 0, lda)), 0.0F, 1.0e-5F,
                      "clatrd_ realifies the leading diagonal entry");
        ASSERT_EQ_FLT(e[0], expected_e[0], 1.0e-5F, "clatrd_ stores the first subdiagonal in E");
        ASSERT_EQ_FLT(cabsf(tau[0] - expected_tau[0]), 0.0F, 1.0e-5F,
                      "clatrd_ stores the reflector scalar for the first panel");
        ASSERT_EQ_FLT(cabsf(MAT(a, 1, 0, lda) - csetf(1.0F, 0.0F)), 0.0F, 0.0F,
                      "clatrd_ writes the Householder head below the diagonal");
        ASSERT_EQ_FLT(cabsf(MAT(a, 2, 0, lda) - MAT(expected_a, 2, 0, lda)), 0.0F, 1.0e-5F,
                      "clatrd_ stores the reflector tail in the first column");
        ASSERT_EQ_FLT(cabsf(WMAT(w, 1, 0, ldw) - WMAT(expected_w, 1, 0, ldw)), 0.0F, 1.0e-5F,
                      "clatrd_ computes the first complex W panel entry");
        ASSERT_EQ_FLT(cabsf(WMAT(w, 2, 0, ldw) - WMAT(expected_w, 2, 0, ldw)), 0.0F, 1.0e-5F,
                      "clatrd_ computes the second complex W panel entry");
        ASSERT_EQ_FLT(e[1], 77.0F, 0.0F, "clatrd_ leaves untouched E entries unchanged");
        ASSERT_EQ_FLT(cabsf(tau[1] - csetf(66.0F, -1.0F)), 0.0F, 0.0F,
                      "clatrd_ leaves untouched TAU entries unchanged");
    }
}

static void test_clatrd_upper_single_panel(void) {
    TEST_CASE("Reduces the last column of a 3x3 Hermitian matrix");
    {
        char uplo = 'U';
        int n = 3;
        int nb = 1;
        int lda = 3;
        int ldw = 3;
        float _Complex a[9] = {csetf(4.0F, 0.0F), csetf(2.0F, -0.5F), csetf(2.0F, -1.0F),
                               csetf(2.0F, 0.5F), csetf(5.0F, 0.0F),  csetf(1.0F, -1.0F),
                               csetf(2.0F, 1.0F), csetf(1.0F, 1.0F),  csetf(6.0F, 3.0F)};
        float _Complex expected_a[9];
        float e[2] = {88.0F, 0.0F};
        float expected_e[2] = {88.0F, 0.0F};
        float _Complex tau[2] = {csetf(99.0F, 2.0F), csetf(0.0F, 0.0F)};
        float _Complex expected_tau[2] = {csetf(99.0F, 2.0F), csetf(0.0F, 0.0F)};
        float _Complex w[9] = {csetf(0.0F, 0.0F)};
        float _Complex expected_w[9] = {csetf(0.0F, 0.0F)};

        memcpy(expected_a, a, sizeof(a));
        compute_expected_upper_nb1(expected_a, lda, expected_e, expected_tau, expected_w, ldw);

        clatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_FLT(e[1], expected_e[1], 1.0e-5F, "clatrd_ stores the final superdiagonal in E");
        ASSERT_EQ_FLT(cabsf(tau[1] - expected_tau[1]), 0.0F, 1.0e-5F,
                      "clatrd_ stores the reflector scalar for the upper panel");
        ASSERT_EQ_FLT(cabsf(MAT(a, 1, 2, lda) - csetf(1.0F, 0.0F)), 0.0F, 0.0F,
                      "clatrd_ writes the Householder head above the diagonal");
        ASSERT_EQ_FLT(cabsf(MAT(a, 0, 2, lda) - MAT(expected_a, 0, 2, lda)), 0.0F, 1.0e-5F,
                      "clatrd_ stores the reflector tail in the last column");
        ASSERT_EQ_FLT(cabsf(WMAT(w, 0, 0, ldw) - WMAT(expected_w, 0, 0, ldw)), 0.0F, 1.0e-5F,
                      "clatrd_ computes the first upper-panel W entry");
        ASSERT_EQ_FLT(cabsf(WMAT(w, 1, 0, ldw) - WMAT(expected_w, 1, 0, ldw)), 0.0F, 1.0e-5F,
                      "clatrd_ computes the second upper-panel W entry");
        ASSERT_EQ_FLT(e[0], 88.0F, 0.0F, "clatrd_ leaves unrelated E entries unchanged in upper mode");
        ASSERT_EQ_FLT(cabsf(tau[0] - csetf(99.0F, 2.0F)), 0.0F, 0.0F,
                      "clatrd_ leaves unrelated TAU entries unchanged in upper mode");
    }
}

static void test_clatrd_quick_return_for_zero_nb(void) {
    TEST_CASE("NB=0 leaves all outputs unchanged");
    {
        char uplo = 'L';
        int n = 3;
        int nb = 0;
        int lda = 3;
        int ldw = 3;
        float _Complex a[9] = {csetf(4.0F, 2.0F),  csetf(1.0F, 2.0F),  csetf(2.0F, -1.0F),
                               csetf(1.0F, -2.0F), csetf(5.0F, 0.0F),  csetf(3.0F, 1.0F),
                               csetf(2.0F, 1.0F),  csetf(3.0F, -1.0F), csetf(6.0F, 0.0F)};
        float _Complex original_a[9];
        float e[2] = {7.0F, 8.0F};
        float _Complex tau[2] = {csetf(9.0F, 1.0F), csetf(10.0F, -1.0F)};
        float _Complex w[9] = {csetf(0.0F, 0.0F), csetf(1.0F, 0.0F), csetf(2.0F, 0.0F),
                               csetf(3.0F, 0.0F), csetf(4.0F, 0.0F), csetf(5.0F, 0.0F),
                               csetf(6.0F, 0.0F), csetf(7.0F, 0.0F), csetf(8.0F, 0.0F)};
        float _Complex original_w[9];

        memcpy(original_a, a, sizeof(a));
        memcpy(original_w, w, sizeof(w));

        clatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_FLT(cabsf(MAT(a, 2, 0, lda) - MAT(original_a, 2, 0, lda)), 0.0F, 0.0F,
                      "clatrd_ leaves A unchanged on NB=0");
        ASSERT_EQ_FLT(e[0], 7.0F, 0.0F, "clatrd_ leaves E unchanged on NB=0");
        ASSERT_EQ_FLT(cabsf(tau[1] - csetf(10.0F, -1.0F)), 0.0F, 0.0F, "clatrd_ leaves TAU unchanged on NB=0");
        ASSERT_EQ_FLT(cabsf(WMAT(w, 2, 2, ldw) - WMAT(original_w, 2, 2, ldw)), 0.0F, 0.0F,
                      "clatrd_ leaves W unchanged on NB=0");
    }
}

int main(void) {
    srand(42);
    test_clatrd_lower_single_panel();
    test_clatrd_upper_single_panel();
    test_clatrd_quick_return_for_zero_nb();
    print_test_summary("clatrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
