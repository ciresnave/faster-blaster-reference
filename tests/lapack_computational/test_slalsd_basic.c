/* Test for slalsd_ live behavior */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_slalsd_validates_parameters(void) {
    char uplo = 'X';
    int smlsiz = 0;
    int n = 1;
    int nrhs = 1;
    float d[1] = {2.0F};
    float e[1] = {0.0F};
    float b[1] = {4.0F};
    int ldb = 1;
    float rcond = 0.0F;
    int rank = -1;
    float work[1] = {0.0F};
    int iwork = 0;
    int info = 0;

    slalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);
    ASSERT_EQ_INT(-1, info, "slalsd_ invalid uplo info");

    uplo = 'U';
    n = -1;
    info = 0;
    slalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);
    ASSERT_EQ_INT(-3, info, "slalsd_ negative n info");

    n = 1;
    nrhs = -1;
    info = 0;
    slalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);
    ASSERT_EQ_INT(-4, info, "slalsd_ negative nrhs info");

    nrhs = 1;
    ldb = 0;
    info = 0;
    slalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);
    ASSERT_EQ_INT(-8, info, "slalsd_ short ldb info");
}

static void test_slalsd_zero_size_sets_rank_zero(void) {
    char uplo = 'U';
    int smlsiz = 0;
    int n = 0;
    int nrhs = 0;
    float d[1] = {0.0F};
    float e[1] = {0.0F};
    float b[1] = {7.0F};
    int ldb = 1;
    float rcond = 0.0F;
    int rank = -1;
    float work[1] = {0.0F};
    int iwork = 0;
    int info = -1;

    slalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);

    ASSERT_EQ_INT(0, info, "slalsd_ zero-size info");
    ASSERT_EQ_INT(0, rank, "slalsd_ zero-size rank");
    ASSERT_EQ_FLT(b[0], 7.0F, 0.0F, "slalsd_ zero-size preserves b");
}

static void test_slalsd_diagonal_case_updates_rank_d_and_solution(void) {
    char uplo = 'U';
    int smlsiz = 0;
    int n = 3;
    int nrhs = 1;
    float d[3] = {4.0F, -0.5F, 0.0F};
    float e[2] = {0.0F, 0.0F};
    float b[3] = {8.0F, -1.0F, 3.0F};
    int ldb = 3;
    float rcond = 0.0F;
    int rank = -1;
    float work[1] = {0.0F};
    int iwork = 0;
    int info = -1;

    slalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);

    ASSERT_EQ_INT(0, info, "slalsd_ diagonal info");
    ASSERT_EQ_INT(2, rank, "slalsd_ diagonal rank");
    ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-5F, "slalsd_ diagonal singular value 0");
    ASSERT_EQ_FLT(d[1], 0.5F, 1.0e-5F, "slalsd_ diagonal singular value 1");
    ASSERT_EQ_FLT(d[2], 0.0F, 1.0e-5F, "slalsd_ diagonal singular value 2");
    ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "slalsd_ diagonal solution 0");
    ASSERT_EQ_FLT(b[1], 2.0F, 1.0e-5F, "slalsd_ diagonal solution 1");
    ASSERT_EQ_FLT(b[2], 0.0F, 1.0e-5F, "slalsd_ diagonal solution 2");
}

static void test_slalsd_lower_bidiagonal_solves_by_forward_substitution(void) {
    char uplo = 'L';
    int smlsiz = 0;
    int n = 2;
    int nrhs = 1;
    float d[2] = {2.0F, 4.0F};
    float e[1] = {1.0F};
    float b[2] = {4.0F, 9.0F};
    int ldb = 2;
    float rcond = 0.0F;
    int rank = -1;
    float work[1] = {0.0F};
    int iwork = 0;
    int info = -1;

    slalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);

    ASSERT_EQ_INT(0, info, "slalsd_ lower bidiagonal info");
    ASSERT_EQ_INT(2, rank, "slalsd_ lower bidiagonal rank");
    ASSERT_EQ_FLT(b[0], 2.0F, 1.0e-5F, "slalsd_ lower bidiagonal solution 0");
    ASSERT_EQ_FLT(b[1], 1.75F, 1.0e-5F, "slalsd_ lower bidiagonal solution 1");
}

static void test_slalsd_upper_bidiagonal_multi_rhs_exact_solve(void) {
    char uplo = 'U';
    int smlsiz = 0;
    int n = 16;
    int nrhs = 4;
    float d[16];
    float e[15];
    float b[16 * 4];
    float expected_x[16 * 4];
    int ldb = 16;
    float rcond = 0.0F;
    int rank = -1;
    float work[1] = {0.0F};
    int iwork = 0;
    int info = -1;

    for (int row = 0; row < n; ++row) {
        d[row] = 8.0F + 0.125F * (float)(row + 1);
        if (row + 1 < n) {
            e[row] = 0.25F / (float)(row + 1);
        }
    }

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            expected_x[row + rhs * ldb] = 0.5F * (float)(rhs + 1) + 0.03125F * (float)(row + 1);
        }
    }

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            float rhs_value = d[row] * expected_x[row + rhs * ldb];

            if (row + 1 < n) {
                rhs_value += e[row] * expected_x[row + 1 + rhs * ldb];
            }

            b[row + rhs * ldb] = rhs_value;
        }
    }

    slalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);

    ASSERT_EQ_INT(0, info, "slalsd_ upper bidiagonal multi-rhs info");
    ASSERT_EQ_INT(16, rank, "slalsd_ upper bidiagonal multi-rhs rank");
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "slalsd_ upper bidiagonal multi-rhs solution[%d,%d]", row, rhs);
            ASSERT_EQ_FLT(b[row + rhs * ldb], expected_x[row + rhs * ldb], 1.0e-4F, label);
        }
    }
}

static void test_slalsd_basic(void) {
    TEST_SUITE("slalsd_ basic");

    TEST_CASE("validates parameters");
    test_slalsd_validates_parameters();

    TEST_CASE("zero-size input returns rank zero");
    test_slalsd_zero_size_sets_rank_zero();

    TEST_CASE("diagonal case updates rank d and solution");
    test_slalsd_diagonal_case_updates_rank_d_and_solution();

    TEST_CASE("lower bidiagonal solve uses forward substitution");
    test_slalsd_lower_bidiagonal_solves_by_forward_substitution();

    TEST_CASE("upper bidiagonal multi-rhs solve preserves the known solution");
    test_slalsd_upper_bidiagonal_multi_rhs_exact_solve();
}

int main(void) {
    srand(42);
    test_slalsd_basic();
    print_test_summary("slalsd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
