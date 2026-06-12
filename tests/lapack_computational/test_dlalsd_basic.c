/* Test for dlalsd_ live behavior */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dlalsd_validates_parameters(void) {
    char uplo = 'X';
    int smlsiz = 0;
    int n = 1;
    int nrhs = 1;
    double d[1] = {2.0};
    double e[1] = {0.0};
    double b[1] = {4.0};
    int ldb = 1;
    double rcond = 0.0;
    int rank = -1;
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;

    dlalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);
    ASSERT_EQ_INT(-1, info, "dlalsd_ invalid uplo info");

    uplo = 'U';
    n = -1;
    info = 0;
    dlalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);
    ASSERT_EQ_INT(-3, info, "dlalsd_ negative n info");

    n = 1;
    nrhs = -1;
    info = 0;
    dlalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);
    ASSERT_EQ_INT(-4, info, "dlalsd_ negative nrhs info");

    nrhs = 1;
    ldb = 0;
    info = 0;
    dlalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);
    ASSERT_EQ_INT(-8, info, "dlalsd_ short ldb info");
}

static void test_dlalsd_zero_size_sets_rank_zero(void) {
    char uplo = 'U';
    int smlsiz = 0;
    int n = 0;
    int nrhs = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double b[1] = {7.0};
    int ldb = 1;
    double rcond = 0.0;
    int rank = -1;
    double work[1] = {0.0};
    int iwork = 0;
    int info = -1;

    dlalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);

    ASSERT_EQ_INT(0, info, "dlalsd_ zero-size info");
    ASSERT_EQ_INT(0, rank, "dlalsd_ zero-size rank");
    ASSERT_EQ_DBL(b[0], 7.0, 0.0, "dlalsd_ zero-size preserves b");
}

static void test_dlalsd_diagonal_case_updates_rank_d_and_solution(void) {
    char uplo = 'U';
    int smlsiz = 0;
    int n = 3;
    int nrhs = 1;
    double d[3] = {4.0, -0.5, 0.0};
    double e[2] = {0.0, 0.0};
    double b[3] = {8.0, -1.0, 3.0};
    int ldb = 3;
    double rcond = 0.0;
    int rank = -1;
    double work[1] = {0.0};
    int iwork = 0;
    int info = -1;

    dlalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);

    ASSERT_EQ_INT(0, info, "dlalsd_ diagonal info");
    ASSERT_EQ_INT(2, rank, "dlalsd_ diagonal rank");
    ASSERT_EQ_DBL(d[0], 4.0, 1.0e-12, "dlalsd_ diagonal singular value 0");
    ASSERT_EQ_DBL(d[1], 0.5, 1.0e-12, "dlalsd_ diagonal singular value 1");
    ASSERT_EQ_DBL(d[2], 0.0, 1.0e-12, "dlalsd_ diagonal singular value 2");
    ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "dlalsd_ diagonal solution 0");
    ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "dlalsd_ diagonal solution 1");
    ASSERT_EQ_DBL(b[2], 0.0, 1.0e-12, "dlalsd_ diagonal solution 2");
}

static void test_dlalsd_lower_bidiagonal_solves_by_forward_substitution(void) {
    char uplo = 'L';
    int smlsiz = 0;
    int n = 2;
    int nrhs = 1;
    double d[2] = {2.0, 4.0};
    double e[1] = {1.0};
    double b[2] = {4.0, 9.0};
    int ldb = 2;
    double rcond = 0.0;
    int rank = -1;
    double work[1] = {0.0};
    int iwork = 0;
    int info = -1;

    dlalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);

    ASSERT_EQ_INT(0, info, "dlalsd_ lower bidiagonal info");
    ASSERT_EQ_INT(2, rank, "dlalsd_ lower bidiagonal rank");
    ASSERT_EQ_DBL(b[0], 2.0, 1.0e-12, "dlalsd_ lower bidiagonal solution 0");
    ASSERT_EQ_DBL(b[1], 1.75, 1.0e-12, "dlalsd_ lower bidiagonal solution 1");
}

static void test_dlalsd_upper_bidiagonal_multi_rhs_exact_solve(void) {
    char uplo = 'U';
    int smlsiz = 0;
    int n = 16;
    int nrhs = 4;
    double d[16];
    double e[15];
    double b[16 * 4];
    double expected_x[16 * 4];
    int ldb = 16;
    double rcond = 0.0;
    int rank = -1;
    double work[1] = {0.0};
    int iwork = 0;
    int info = -1;

    for (int row = 0; row < n; ++row) {
        d[row] = 8.0 + 0.125 * (double)(row + 1);
        if (row + 1 < n) {
            e[row] = 0.25 / (double)(row + 1);
        }
    }

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            expected_x[row + rhs * ldb] = 0.5 * (double)(rhs + 1) + 0.03125 * (double)(row + 1);
        }
    }

    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            double rhs_value = d[row] * expected_x[row + rhs * ldb];

            if (row + 1 < n) {
                rhs_value += e[row] * expected_x[row + 1 + rhs * ldb];
            }

            b[row + rhs * ldb] = rhs_value;
        }
    }

    dlalsd_(&uplo, &smlsiz, &n, &nrhs, d, e, b, &ldb, &rcond, &rank, work, &iwork, &info);

    ASSERT_EQ_INT(0, info, "dlalsd_ upper bidiagonal multi-rhs info");
    ASSERT_EQ_INT(16, rank, "dlalsd_ upper bidiagonal multi-rhs rank");
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "dlalsd_ upper bidiagonal multi-rhs solution[%d,%d]", row, rhs);
            ASSERT_EQ_DBL(b[row + rhs * ldb], expected_x[row + rhs * ldb], 1.0e-11, label);
        }
    }
}

static void test_dlalsd_basic(void) {
    TEST_SUITE("dlalsd_ basic");

    TEST_CASE("validates parameters");
    test_dlalsd_validates_parameters();

    TEST_CASE("zero-size input returns rank zero");
    test_dlalsd_zero_size_sets_rank_zero();

    TEST_CASE("diagonal case updates rank d and solution");
    test_dlalsd_diagonal_case_updates_rank_d_and_solution();

    TEST_CASE("lower bidiagonal solve uses forward substitution");
    test_dlalsd_lower_bidiagonal_solves_by_forward_substitution();

    TEST_CASE("upper bidiagonal multi-rhs solve preserves the known solution");
    test_dlalsd_upper_bidiagonal_multi_rhs_exact_solve();
}

int main(void) {
    srand(42);
    test_dlalsd_basic();
    print_test_summary("dlalsd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
