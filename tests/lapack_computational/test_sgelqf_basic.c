/* Deterministic tests for sgelqf_. */
#include "../test_common.h"
#include <blas_reference.h>

#define IDX(row, col, ld) ((row) + ((col) * (ld)))

static void initialize_storage(float *storage, int storage_ld, int ncols, float top_base, float bottom_base) {
    for (int col = 0; col < ncols; ++col) {
        storage[IDX(0, col, storage_ld)] = top_base + (float)col;
        storage[IDX(storage_ld - 1, col, storage_ld)] = bottom_base + (float)col;
    }
}

static void load_active_matrix(float *storage, int storage_ld, int m, int ncols, const float *values) {
    for (int col = 0; col < ncols; ++col) {
        for (int row = 0; row < m; ++row) {
            storage[IDX(row + 1, col, storage_ld)] = values[IDX(row, col, m)];
        }
    }
}

static void assert_guard_rows_unchanged(const float *storage, int storage_ld, int ncols, float top_base,
                                        float bottom_base, const char *label) {
    for (int col = 0; col < ncols; ++col) {
        ASSERT_EQ_FLT(storage[IDX(0, col, storage_ld)], top_base + (float)col, 0.0F, label);
        ASSERT_EQ_FLT(storage[IDX(storage_ld - 1, col, storage_ld)], bottom_base + (float)col, 0.0F, label);
    }
}

static void assert_active_matrix_equals(const float *storage, int storage_ld, int m, int ncols, const float *expected,
                                        float tol, const char *label) {
    for (int col = 0; col < ncols; ++col) {
        for (int row = 0; row < m; ++row) {
            ASSERT_EQ_FLT(storage[IDX(row + 1, col, storage_ld)], expected[IDX(row, col, m)], tol, label);
        }
    }
}

static void test_sgelqf_basic(void) {
    TEST_SUITE("sgelqf_ basic");

    TEST_CASE("Factors one row with offset non-unit leading dimension");
    {
        int m = 1;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        float storage[9] = {0.0F};
        float original[3] = {3.0F, 4.0F, 0.0F};
        float expected[3] = {-5.0F, 0.5F, 0.0F};
        float tau[1] = {-7.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int info = -1;

        initialize_storage(storage, lda, n, 100.0F, 200.0F);
        load_active_matrix(storage, lda, m, n, original);

        sgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgelqf_ succeeds on offset storage");
        assert_guard_rows_unchanged(storage, lda, n, 100.0F, 200.0F, "guard rows remain unchanged");
        assert_active_matrix_equals(storage, lda, m, n, expected, 1.0e-5F,
                                    "offset factorization matches expected values");
        ASSERT_EQ_FLT(tau[0], 1.6F, 1.0e-5F, "sgelqf_ computes expected tau on offset storage");
    }

    TEST_CASE("Leaves axis-aligned row unchanged with non-unit leading dimension when reflector norm is zero");
    {
        int m = 1;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        float storage[9] = {0.0F};
        float original[3] = {5.0F, 0.0F, 0.0F};
        float tau[1] = {-3.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int info = -1;

        initialize_storage(storage, lda, n, 110.0F, 210.0F);
        load_active_matrix(storage, lda, m, n, original);

        sgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgelqf_ succeeds on axis-aligned row");
        assert_guard_rows_unchanged(storage, lda, n, 110.0F, 210.0F, "axis-aligned guard rows remain unchanged");
        assert_active_matrix_equals(storage, lda, m, n, original, 0.0F, "axis-aligned row stays unchanged");
        ASSERT_EQ_FLT(tau[0], 0.0F, 0.0F, "sgelqf_ emits zero tau for an axis-aligned row");
    }

    TEST_CASE("Workspace query reports minimal size and preserves non-unit layout storage");
    {
        int m = 1;
        int n = 2;
        int lda = 3;
        int lwork = -1;
        float storage[6] = {0.0F};
        float original[2] = {8.0F, 0.0F};
        float tau[1] = {13.0F};
        float work[1] = {-9.0F};
        int info = -1;

        initialize_storage(storage, lda, n, 120.0F, 220.0F);
        load_active_matrix(storage, lda, m, n, original);

        sgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgelqf_ workspace query succeeds");
        ASSERT_EQ_FLT(work[0], 1.0F, 0.0F, "sgelqf_ reports minimal workspace size");
        ASSERT_EQ_FLT(tau[0], 13.0F, 0.0F, "workspace query preserves tau");
        assert_guard_rows_unchanged(storage, lda, n, 120.0F, 220.0F, "workspace query preserves guard rows");
        assert_active_matrix_equals(storage, lda, m, n, original, 0.0F, "workspace query preserves active matrix");
    }

    TEST_CASE("Quick return with zero rows preserves non-unit layout sentinels");
    {
        int m = 0;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        float storage[9] = {0.0F};
        float tau[1] = {9.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};
        int info = -1;

        initialize_storage(storage, lda, n, 130.0F, 230.0F);

        sgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgelqf_ quick return with zero rows succeeds");
        ASSERT_EQ_FLT(tau[0], 9.0F, 0.0F, "quick return preserves tau");
        assert_guard_rows_unchanged(storage, lda, n, 130.0F, 230.0F, "quick return preserves guard rows");
    }

    TEST_CASE("Rejects invalid lda without touching non-unit layout storage");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int storage_ld = 4;
        float storage[8] = {0.0F};
        float original[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float tau[2] = {9.0F, 10.0F};
        float work[2] = {0.0F, 0.0F};
        int info = -1;

        initialize_storage(storage, storage_ld, n, 140.0F, 240.0F);
        load_active_matrix(storage, storage_ld, m, n, original);

        sgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -4, "sgelqf_ reports invalid lda");
        ASSERT_EQ_FLT(tau[0], 9.0F, 0.0F, "invalid lda preserves tau[0]");
        ASSERT_EQ_FLT(tau[1], 10.0F, 0.0F, "invalid lda preserves tau[1]");
        assert_guard_rows_unchanged(storage, storage_ld, n, 140.0F, 240.0F, "invalid lda preserves guard rows");
        assert_active_matrix_equals(storage, storage_ld, m, n, original, 0.0F, "invalid lda preserves active matrix");
    }

    TEST_CASE("Rejects negative n without touching non-unit layout storage");
    {
        int m = 1;
        int n = -1;
        int lda = 3;
        int lwork = 1;
        float storage[3] = {0.0F};
        float original[1] = {6.0F};
        float tau[1] = {11.0F};
        float work[1] = {0.0F};
        int info = -1;

        initialize_storage(storage, lda, 1, 150.0F, 250.0F);
        load_active_matrix(storage, lda, m, 1, original);

        sgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, "sgelqf_ reports negative n");
        ASSERT_EQ_FLT(tau[0], 11.0F, 0.0F, "negative n preserves tau");
        assert_guard_rows_unchanged(storage, lda, 1, 150.0F, 250.0F, "negative n preserves guard rows");
        assert_active_matrix_equals(storage, lda, m, 1, original, 0.0F, "negative n preserves active matrix");
    }
}

int main(void) {
    srand(42);
    test_sgelqf_basic();
    print_test_summary("sgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
