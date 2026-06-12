/* Deterministic tests for dgelqf_. */
#include "../test_common.h"
#include <blas_reference.h>

#define IDX(row, col, ld) ((row) + ((col) * (ld)))

static void initialize_storage(double *storage, int storage_ld, int ncols, double top_base, double bottom_base) {
    for (int col = 0; col < ncols; ++col) {
        storage[IDX(0, col, storage_ld)] = top_base + (double)col;
        storage[IDX(storage_ld - 1, col, storage_ld)] = bottom_base + (double)col;
    }
}

static void load_active_matrix(double *storage, int storage_ld, int m, int ncols, const double *values) {
    for (int col = 0; col < ncols; ++col) {
        for (int row = 0; row < m; ++row) {
            storage[IDX(row + 1, col, storage_ld)] = values[IDX(row, col, m)];
        }
    }
}

static void assert_guard_rows_unchanged(const double *storage, int storage_ld, int ncols, double top_base,
                                        double bottom_base, const char *label) {
    for (int col = 0; col < ncols; ++col) {
        ASSERT_EQ_DBL(storage[IDX(0, col, storage_ld)], top_base + (double)col, 0.0, label);
        ASSERT_EQ_DBL(storage[IDX(storage_ld - 1, col, storage_ld)], bottom_base + (double)col, 0.0, label);
    }
}

static void assert_active_matrix_equals(const double *storage, int storage_ld, int m, int ncols, const double *expected,
                                        double tol, const char *label) {
    for (int col = 0; col < ncols; ++col) {
        for (int row = 0; row < m; ++row) {
            ASSERT_EQ_DBL(storage[IDX(row + 1, col, storage_ld)], expected[IDX(row, col, m)], tol, label);
        }
    }
}

static void test_dgelqf_basic(void) {
    TEST_SUITE("dgelqf_ basic");

    TEST_CASE("Factors one row with offset non-unit leading dimension");
    {
        int m = 1;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        double storage[9] = {0.0};
        double original[3] = {3.0, 4.0, 0.0};
        double expected[3] = {-5.0, 0.5, 0.0};
        double tau[1] = {-7.0};
        double work[3] = {0.0, 0.0, 0.0};
        int info = -1;

        initialize_storage(storage, lda, n, 100.0, 200.0);
        load_active_matrix(storage, lda, m, n, original);

        dgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgelqf_ succeeds on offset storage");
        assert_guard_rows_unchanged(storage, lda, n, 100.0, 200.0, "guard rows remain unchanged");
        assert_active_matrix_equals(storage, lda, m, n, expected, 1.0e-12,
                                    "offset factorization matches expected values");
        ASSERT_EQ_DBL(tau[0], 1.6, 1.0e-12, "dgelqf_ computes expected tau on offset storage");
    }

    TEST_CASE("Leaves axis-aligned row unchanged with non-unit leading dimension when reflector norm is zero");
    {
        int m = 1;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        double storage[9] = {0.0};
        double original[3] = {5.0, 0.0, 0.0};
        double tau[1] = {-3.0};
        double work[3] = {0.0, 0.0, 0.0};
        int info = -1;

        initialize_storage(storage, lda, n, 110.0, 210.0);
        load_active_matrix(storage, lda, m, n, original);

        dgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgelqf_ succeeds on axis-aligned row");
        assert_guard_rows_unchanged(storage, lda, n, 110.0, 210.0, "axis-aligned guard rows remain unchanged");
        assert_active_matrix_equals(storage, lda, m, n, original, 0.0, "axis-aligned row stays unchanged");
        ASSERT_EQ_DBL(tau[0], 0.0, 0.0, "dgelqf_ emits zero tau for an axis-aligned row");
    }

    TEST_CASE("Workspace query reports minimal size and preserves non-unit layout storage");
    {
        int m = 1;
        int n = 2;
        int lda = 3;
        int lwork = -1;
        double storage[6] = {0.0};
        double original[2] = {8.0, 0.0};
        double tau[1] = {13.0};
        double work[1] = {-9.0};
        int info = -1;

        initialize_storage(storage, lda, n, 120.0, 220.0);
        load_active_matrix(storage, lda, m, n, original);

        dgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgelqf_ workspace query succeeds");
        ASSERT_EQ_DBL(work[0], 1.0, 0.0, "dgelqf_ reports minimal workspace size");
        ASSERT_EQ_DBL(tau[0], 13.0, 0.0, "workspace query preserves tau");
        assert_guard_rows_unchanged(storage, lda, n, 120.0, 220.0, "workspace query preserves guard rows");
        assert_active_matrix_equals(storage, lda, m, n, original, 0.0, "workspace query preserves active matrix");
    }

    TEST_CASE("Quick return with zero rows preserves non-unit layout sentinels");
    {
        int m = 0;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        double storage[9] = {0.0};
        double tau[1] = {9.0};
        double work[3] = {0.0, 0.0, 0.0};
        int info = -1;

        initialize_storage(storage, lda, n, 130.0, 230.0);

        dgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "dgelqf_ quick return with zero rows succeeds");
        ASSERT_EQ_DBL(tau[0], 9.0, 0.0, "quick return preserves tau");
        assert_guard_rows_unchanged(storage, lda, n, 130.0, 230.0, "quick return preserves guard rows");
    }

    TEST_CASE("Rejects invalid lda without touching non-unit layout storage");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int storage_ld = 4;
        double storage[8] = {0.0};
        double original[4] = {1.0, 2.0, 3.0, 4.0};
        double tau[2] = {9.0, 10.0};
        double work[2] = {0.0, 0.0};
        int info = -1;

        initialize_storage(storage, storage_ld, n, 140.0, 240.0);
        load_active_matrix(storage, storage_ld, m, n, original);

        dgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -4, "dgelqf_ reports invalid lda");
        ASSERT_EQ_DBL(tau[0], 9.0, 0.0, "invalid lda preserves tau[0]");
        ASSERT_EQ_DBL(tau[1], 10.0, 0.0, "invalid lda preserves tau[1]");
        assert_guard_rows_unchanged(storage, storage_ld, n, 140.0, 240.0, "invalid lda preserves guard rows");
        assert_active_matrix_equals(storage, storage_ld, m, n, original, 0.0, "invalid lda preserves active matrix");
    }

    TEST_CASE("Rejects negative n without touching non-unit layout storage");
    {
        int m = 1;
        int n = -1;
        int lda = 3;
        int lwork = 1;
        double storage[3] = {0.0};
        double original[1] = {6.0};
        double tau[1] = {11.0};
        double work[1] = {0.0};
        int info = -1;

        initialize_storage(storage, lda, 1, 150.0, 250.0);
        load_active_matrix(storage, lda, m, 1, original);

        dgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, "dgelqf_ reports negative n");
        ASSERT_EQ_DBL(tau[0], 11.0, 0.0, "negative n preserves tau");
        assert_guard_rows_unchanged(storage, lda, 1, 150.0, 250.0, "negative n preserves guard rows");
        assert_active_matrix_equals(storage, lda, m, 1, original, 0.0, "negative n preserves active matrix");
    }
}

int main(void) {
    srand(42);
    test_dgelqf_basic();
    print_test_summary("dgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
