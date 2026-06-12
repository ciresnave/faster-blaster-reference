/* Test for dhetrd_ live behavior */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dhetrd_validates_n_and_lda(void) {
    char uplo = 'X';
    int n = -1;
    double a[1] = {1.0};
    int lda = 1;
    double d[1] = {2.0};
    double e[1] = {3.0};
    double tau[1] = {4.0};
    double work[1] = {5.0};
    int lwork = 0;
    int info = 0;

    dhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
    ASSERT_EQ_INT(-2, info, "dhetrd_ negative n info");

    n = 2;
    lda = 1;
    info = 0;
    dhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);
    ASSERT_EQ_INT(-4, info, "dhetrd_ short lda info");
}

static void test_dhetrd_zero_size_preserves_outputs(void) {
    char uplo = 'U';
    int n = 0;
    double a[1] = {1.0};
    int lda = 0;
    double d[2] = {2.0, 3.0};
    double e[2] = {4.0, 5.0};
    double tau[2] = {6.0, 7.0};
    double work[1] = {8.0};
    int lwork = 0;
    int info = -1;

    dhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "dhetrd_ zero-size info");
    ASSERT_EQ_DBL(d[0], 2.0, 0.0, "dhetrd_ zero-size preserves d[0]");
    ASSERT_EQ_DBL(d[1], 3.0, 0.0, "dhetrd_ zero-size preserves d[1]");
    ASSERT_EQ_DBL(e[0], 4.0, 0.0, "dhetrd_ zero-size preserves e[0]");
    ASSERT_EQ_DBL(tau[0], 6.0, 0.0, "dhetrd_ zero-size preserves tau[0]");
}

static void test_dhetrd_extracts_diagonal_and_zeroes_active_e_tau(void) {
    char uplo = 'L';
    int n = 3;
    double a[12] = {
        4.0, 9.0, 8.0, -1.0, 7.0, -2.5, 6.0, -2.0, 5.0, 4.0, 3.5, -3.0,
    };
    int lda = 4;
    double d[4] = {99.0, 98.0, 97.0, 96.0};
    double e[4] = {95.0, 94.0, 93.0, 92.0};
    double tau[4] = {91.0, 90.0, 89.0, 88.0};
    double work[1] = {87.0};
    int lwork = 1;
    int info = -1;

    dhetrd_(&uplo, &n, a, &lda, d, e, tau, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "dhetrd_ valid info");
    ASSERT_EQ_DBL(d[0], 4.0, 0.0, "dhetrd_ d[0]");
    ASSERT_EQ_DBL(d[1], -2.5, 0.0, "dhetrd_ d[1]");
    ASSERT_EQ_DBL(d[2], 3.5, 0.0, "dhetrd_ d[2]");
    ASSERT_EQ_DBL(d[3], 96.0, 0.0, "dhetrd_ preserves d tail");
    ASSERT_EQ_DBL(e[0], 0.0, 0.0, "dhetrd_ e[0]");
    ASSERT_EQ_DBL(e[1], 0.0, 0.0, "dhetrd_ e[1]");
    ASSERT_EQ_DBL(e[2], 93.0, 0.0, "dhetrd_ preserves e tail");
    ASSERT_EQ_DBL(tau[0], 0.0, 0.0, "dhetrd_ tau[0]");
    ASSERT_EQ_DBL(tau[1], 0.0, 0.0, "dhetrd_ tau[1]");
    ASSERT_EQ_DBL(tau[2], 89.0, 0.0, "dhetrd_ preserves tau tail");
    ASSERT_EQ_DBL(work[0], 87.0, 0.0, "dhetrd_ preserves work");
}

static void test_dhetrd_basic(void) {
    TEST_SUITE("dhetrd_ basic");

    TEST_CASE("validates n and lda");
    test_dhetrd_validates_n_and_lda();

    TEST_CASE("zero-size input preserves outputs");
    test_dhetrd_zero_size_preserves_outputs();

    TEST_CASE("valid input extracts diagonal and zeroes active e tau");
    test_dhetrd_extracts_diagonal_and_zeroes_active_e_tau();
}

int main(void) {
    srand(42);
    test_dhetrd_basic();
    print_test_summary("dhetrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
