/* Tests for slatrd_ */
#include "../blas_ref_bridges.h"
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>


#define MAT(a, row, col, lda) ((a)[(row) + ((col) * (lda))])
#define WMAT(w, row, col, ldw) ((w)[(row) + ((col) * (ldw))])

static void compute_expected_lower_nb1(float *a, int lda, float *e, float *tau, float *w, int ldw) {
    const float one = 1.0F;
    const float zero = 0.0F;
    const float half = 0.5F;
    const int inc1 = 1;
    int reflector_n = 2;
    float alpha = MAT(a, 1, 0, lda);

    slarfg_(&reflector_n, &alpha, &MAT(a, 2, 0, lda), &inc1, &tau[0]);
    e[0] = alpha;
    MAT(a, 1, 0, lda) = one;

    ssymv_ref('L', 2, one, &MAT(a, 1, 1, lda), lda, &MAT(a, 1, 0, lda), inc1, zero, &WMAT(w, 1, 0, ldw), inc1);
    cblas_sscal(2, tau[0], &WMAT(w, 1, 0, ldw), inc1);

    float work_alpha = -half * tau[0] * cblas_sdot(2, &WMAT(w, 1, 0, ldw), inc1, &MAT(a, 1, 0, lda), inc1);
    cblas_saxpy(2, work_alpha, &MAT(a, 1, 0, lda), inc1, &WMAT(w, 1, 0, ldw), inc1);
}

static void compute_expected_upper_nb1(float *a, int lda, float *e, float *tau, float *w, int ldw) {
    const float one = 1.0F;
    const float zero = 0.0F;
    const float half = 0.5F;
    const int inc1 = 1;
    int reflector_n = 2;
    float alpha = MAT(a, 1, 2, lda);

    slarfg_(&reflector_n, &alpha, &MAT(a, 0, 2, lda), &inc1, &tau[1]);
    e[1] = alpha;
    MAT(a, 1, 2, lda) = one;

    ssymv_ref('U', 2, one, a, lda, &MAT(a, 0, 2, lda), inc1, zero, &WMAT(w, 0, 0, ldw), inc1);
    cblas_sscal(2, tau[1], &WMAT(w, 0, 0, ldw), inc1);

    float work_alpha = -half * tau[1] * cblas_sdot(2, &WMAT(w, 0, 0, ldw), inc1, &MAT(a, 0, 2, lda), inc1);
    cblas_saxpy(2, work_alpha, &MAT(a, 0, 2, lda), inc1, &WMAT(w, 0, 0, ldw), inc1);
}

static void test_slatrd_lower_single_panel(void) {
    TEST_SUITE("slatrd_ basic");
    TEST_CASE("Reduces the first column of a 3x3 symmetric matrix");
    {
        char uplo = 'L';
        int n = 3;
        int nb = 1;
        int lda = 3;
        int ldw = 3;
        float a[9] = {4.0F, 1.0F, 2.0F, 1.0F, 5.0F, 3.0F, 2.0F, 3.0F, 6.0F};
        float expected_a[9];
        float e[2] = {0.0F, 77.0F};
        float expected_e[2] = {0.0F, 77.0F};
        float tau[2] = {0.0F, 66.0F};
        float expected_tau[2] = {0.0F, 66.0F};
        float w[9] = {0.0F};
        float expected_w[9] = {0.0F};

        memcpy(expected_a, a, sizeof(a));
        compute_expected_lower_nb1(expected_a, lda, expected_e, expected_tau, expected_w, ldw);

        slatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_FLT(e[0], expected_e[0], 1.0e-6F, "slatrd_ stores the first subdiagonal in E");
        ASSERT_EQ_FLT(tau[0], expected_tau[0], 1.0e-6F, "slatrd_ stores the reflector scalar for the first panel");
        ASSERT_EQ_FLT(MAT(a, 1, 0, lda), 1.0F, 0.0F, "slatrd_ writes the Householder head below the diagonal");
        ASSERT_EQ_FLT(MAT(a, 2, 0, lda), MAT(expected_a, 2, 0, lda), 1.0e-6F,
                      "slatrd_ stores the reflector tail in the first column");
        ASSERT_EQ_FLT(WMAT(w, 1, 0, ldw), WMAT(expected_w, 1, 0, ldw), 1.0e-6F,
                      "slatrd_ computes the first W panel entry");
        ASSERT_EQ_FLT(WMAT(w, 2, 0, ldw), WMAT(expected_w, 2, 0, ldw), 1.0e-6F,
                      "slatrd_ computes the second W panel entry");
        ASSERT_EQ_FLT(e[1], 77.0F, 0.0F, "slatrd_ leaves untouched E entries unchanged");
        ASSERT_EQ_FLT(tau[1], 66.0F, 0.0F, "slatrd_ leaves untouched TAU entries unchanged");
    }
}

static void test_slatrd_upper_single_panel(void) {
    TEST_CASE("Reduces the last column of a 3x3 symmetric matrix");
    {
        char uplo = 'U';
        int n = 3;
        int nb = 1;
        int lda = 3;
        int ldw = 3;
        float a[9] = {4.0F, 2.0F, 2.0F, 2.0F, 5.0F, 1.0F, 2.0F, 1.0F, 6.0F};
        float expected_a[9];
        float e[2] = {88.0F, 0.0F};
        float expected_e[2] = {88.0F, 0.0F};
        float tau[2] = {99.0F, 0.0F};
        float expected_tau[2] = {99.0F, 0.0F};
        float w[9] = {0.0F};
        float expected_w[9] = {0.0F};

        memcpy(expected_a, a, sizeof(a));
        compute_expected_upper_nb1(expected_a, lda, expected_e, expected_tau, expected_w, ldw);

        slatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_FLT(e[1], expected_e[1], 1.0e-6F, "slatrd_ stores the final superdiagonal in E");
        ASSERT_EQ_FLT(tau[1], expected_tau[1], 1.0e-6F, "slatrd_ stores the reflector scalar for the upper panel");
        ASSERT_EQ_FLT(MAT(a, 1, 2, lda), 1.0F, 0.0F, "slatrd_ writes the Householder head above the diagonal");
        ASSERT_EQ_FLT(MAT(a, 0, 2, lda), MAT(expected_a, 0, 2, lda), 1.0e-6F,
                      "slatrd_ stores the reflector tail in the last column");
        ASSERT_EQ_FLT(WMAT(w, 0, 0, ldw), WMAT(expected_w, 0, 0, ldw), 1.0e-6F,
                      "slatrd_ computes the first upper-panel W entry");
        ASSERT_EQ_FLT(WMAT(w, 1, 0, ldw), WMAT(expected_w, 1, 0, ldw), 1.0e-6F,
                      "slatrd_ computes the second upper-panel W entry");
        ASSERT_EQ_FLT(e[0], 88.0F, 0.0F, "slatrd_ leaves unrelated E entries unchanged in upper mode");
        ASSERT_EQ_FLT(tau[0], 99.0F, 0.0F, "slatrd_ leaves unrelated TAU entries unchanged in upper mode");
    }
}

static void test_slatrd_quick_return_for_zero_nb(void) {
    TEST_CASE("NB=0 leaves all outputs unchanged");
    {
        char uplo = 'L';
        int n = 3;
        int nb = 0;
        int lda = 3;
        int ldw = 3;
        float a[9] = {4.0F, 1.0F, 2.0F, 1.0F, 5.0F, 3.0F, 2.0F, 3.0F, 6.0F};
        float original_a[9];
        float e[2] = {7.0F, 8.0F};
        float tau[2] = {9.0F, 10.0F};
        float w[9] = {0.0F, 1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
        float original_w[9];

        memcpy(original_a, a, sizeof(a));
        memcpy(original_w, w, sizeof(w));

        slatrd_(&uplo, &n, &nb, a, &lda, e, tau, w, &ldw);

        ASSERT_EQ_FLT(MAT(a, 2, 0, lda), MAT(original_a, 2, 0, lda), 0.0F, "slatrd_ leaves A unchanged on NB=0");
        ASSERT_EQ_FLT(e[0], 7.0F, 0.0F, "slatrd_ leaves E unchanged on NB=0");
        ASSERT_EQ_FLT(tau[1], 10.0F, 0.0F, "slatrd_ leaves TAU unchanged on NB=0");
        ASSERT_EQ_FLT(WMAT(w, 2, 2, ldw), WMAT(original_w, 2, 2, ldw), 0.0F, "slatrd_ leaves W unchanged on NB=0");
    }
}

int main(void) {
    srand(42);
    test_slatrd_lower_single_panel();
    test_slatrd_upper_single_panel();
    test_slatrd_quick_return_for_zero_nb();
    print_test_summary("slatrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
