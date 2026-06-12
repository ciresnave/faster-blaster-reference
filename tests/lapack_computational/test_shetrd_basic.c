/* Test for shetrd_ live behavior */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_shetrd_validates_n_and_lda(void) {
    char uplo = 'X';
    int n = -1;
    float a[1] = {1.0F};
    int lda = 1;
    float d[1] = {2.0F};
    float e[1] = {3.0F};
    float tau[1] = {4.0F};
    float work[1] = {5.0F};
    int lwork = 0;
    int info = 0;

    shetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
    ASSERT_EQ_INT(-2, info, "shetrd_ negative n info");

    n = 2;
    lda = 1;
    info = 0;
    shetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
    ASSERT_EQ_INT(-4, info, "shetrd_ short lda info");
}

static void test_shetrd_zero_size_preserves_outputs(void) {
    char uplo = 'U';
    int n = 0;
    float a[1] = {1.0F};
    int lda = 0;
    float d[2] = {2.0F, 3.0F};
    float e[2] = {4.0F, 5.0F};
    float tau[2] = {6.0F, 7.0F};
    float work[1] = {8.0F};
    int lwork = 0;
    int info = -1;

    shetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "shetrd_ zero-size info");
    ASSERT_EQ_FLT(d[0], 2.0F, 0.0F, "shetrd_ zero-size preserves d[0]");
    ASSERT_EQ_FLT(d[1], 3.0F, 0.0F, "shetrd_ zero-size preserves d[1]");
    ASSERT_EQ_FLT(e[0], 4.0F, 0.0F, "shetrd_ zero-size preserves e[0]");
    ASSERT_EQ_FLT(tau[0], 6.0F, 0.0F, "shetrd_ zero-size preserves tau[0]");
}

static void test_shetrd_extracts_diagonal_and_zeroes_active_e_tau(void) {
    char uplo = 'L';
    int n = 3;
    float a[12] = {
        4.0F, 9.0F, 8.0F, -1.0F, 7.0F, -2.5F, 6.0F, -2.0F, 5.0F, 4.0F, 3.5F, -3.0F,
    };
    int lda = 4;
    float d[4] = {99.0F, 98.0F, 97.0F, 96.0F};
    float e[4] = {95.0F, 94.0F, 93.0F, 92.0F};
    float tau[4] = {91.0F, 90.0F, 89.0F, 88.0F};
    float work[1] = {87.0F};
    int lwork = 1;
    int info = -1;

    shetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "shetrd_ valid info");
    ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "shetrd_ d[0]");
    ASSERT_EQ_FLT(d[1], -2.5F, 0.0F, "shetrd_ d[1]");
    ASSERT_EQ_FLT(d[2], 3.5F, 0.0F, "shetrd_ d[2]");
    ASSERT_EQ_FLT(d[3], 96.0F, 0.0F, "shetrd_ preserves d tail");
    ASSERT_EQ_FLT(e[0], 0.0F, 0.0F, "shetrd_ e[0]");
    ASSERT_EQ_FLT(e[1], 0.0F, 0.0F, "shetrd_ e[1]");
    ASSERT_EQ_FLT(e[2], 93.0F, 0.0F, "shetrd_ preserves e tail");
    ASSERT_EQ_FLT(tau[0], 0.0F, 0.0F, "shetrd_ tau[0]");
    ASSERT_EQ_FLT(tau[1], 0.0F, 0.0F, "shetrd_ tau[1]");
    ASSERT_EQ_FLT(tau[2], 89.0F, 0.0F, "shetrd_ preserves tau tail");
    ASSERT_EQ_FLT(work[0], 87.0F, 0.0F, "shetrd_ preserves work");
}

static void test_shetrd_basic(void) {
    TEST_SUITE("shetrd_ basic");

    TEST_CASE("validates n and lda");
    test_shetrd_validates_n_and_lda();

    TEST_CASE("zero-size input preserves outputs");
    test_shetrd_zero_size_preserves_outputs();

    TEST_CASE("valid input extracts diagonal and zeroes active e tau");
    test_shetrd_extracts_diagonal_and_zeroes_active_e_tau();
}

int main(void) {
    srand(42);
    test_shetrd_basic();
    print_test_summary("shetrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
