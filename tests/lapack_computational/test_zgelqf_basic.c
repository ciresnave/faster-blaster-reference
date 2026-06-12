/* Deterministic tests for zgelqf_. */
#include "../test_common.h"
#include <blas_reference.h>

#define IDX(row, col, ld) ((row) + ((col) * (ld)))

static double _Complex make_complex(double real, double imag) {
    return real + (imag * _Complex_I);
}

static void initialize_storage(double _Complex *storage, int storage_ld, int ncols, double top_base,
                               double bottom_base) {
    for (int col = 0; col < ncols; ++col) {
        storage[IDX(0, col, storage_ld)] = make_complex(top_base + (double)col, 0.25 * (double)(col + 1));
        storage[IDX(storage_ld - 1, col, storage_ld)] =
            make_complex(bottom_base + (double)col, -0.5 * (double)(col + 1));
    }
}

static void load_active_matrix(double _Complex *storage, int storage_ld, int m, int ncols,
                               const double _Complex *values) {
    for (int col = 0; col < ncols; ++col) {
        for (int row = 0; row < m; ++row) {
            storage[IDX(row + 1, col, storage_ld)] = values[IDX(row, col, m)];
        }
    }
}

static void assert_guard_rows_unchanged(const double _Complex *storage, int storage_ld, int ncols, double top_base,
                                        double bottom_base, const char *label) {
    for (int col = 0; col < ncols; ++col) {
        double _Complex top_expected = make_complex(top_base + (double)col, 0.25 * (double)(col + 1));
        double _Complex bottom_expected = make_complex(bottom_base + (double)col, -0.5 * (double)(col + 1));
        ASSERT_EQ_DBL(creal(storage[IDX(0, col, storage_ld)]), creal(top_expected), 0.0, label);
        ASSERT_EQ_DBL(cimag(storage[IDX(0, col, storage_ld)]), cimag(top_expected), 0.0, label);
        ASSERT_EQ_DBL(creal(storage[IDX(storage_ld - 1, col, storage_ld)]), creal(bottom_expected), 0.0, label);
        ASSERT_EQ_DBL(cimag(storage[IDX(storage_ld - 1, col, storage_ld)]), cimag(bottom_expected), 0.0, label);
    }
}

static void assert_active_matrix_equals(const double _Complex *storage, int storage_ld, int m, int ncols,
                                        const double _Complex *expected, double tol, const char *label) {
    for (int col = 0; col < ncols; ++col) {
        for (int row = 0; row < m; ++row) {
            ASSERT_EQ_DBL(creal(storage[IDX(row + 1, col, storage_ld)]), creal(expected[IDX(row, col, m)]), tol, label);
            ASSERT_EQ_DBL(cimag(storage[IDX(row + 1, col, storage_ld)]), cimag(expected[IDX(row, col, m)]), tol, label);
        }
    }
}

static void test_zgelqf_basic(void) {
    TEST_SUITE("zgelqf_ basic");

    TEST_CASE("Factors one row with offset non-unit leading dimension");
    {
        int m = 1;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        double _Complex storage[9] = {0.0};
        double _Complex original[3] = {make_complex(3.0, 0.0), make_complex(4.0, 0.0), make_complex(0.0, 0.0)};
        double _Complex expected[3] = {make_complex(-5.0, 0.0), make_complex(0.5, 0.0), make_complex(0.0, 0.0)};
        double _Complex tau[1] = {make_complex(-7.0, 2.0)};
        double _Complex work[3] = {make_complex(0.0, 0.0), make_complex(0.0, 0.0), make_complex(0.0, 0.0)};
        int info = -1;

        initialize_storage(storage, lda, n, 100.0, 200.0);
        load_active_matrix(storage, lda, m, n, original);

        zgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgelqf_ succeeds on offset storage");
        assert_guard_rows_unchanged(storage, lda, n, 100.0, 200.0, "guard rows remain unchanged");
        assert_active_matrix_equals(storage, lda, m, n, expected, 1.0e-12,
                                    "offset factorization matches expected values");
        ASSERT_EQ_DBL(creal(tau[0]), 1.6, 1.0e-12, "zgelqf_ computes expected real tau on offset storage");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 1.0e-12, "zgelqf_ computes zero imaginary tau on offset storage");
    }

    TEST_CASE("Leaves axis-aligned row unchanged with non-unit leading dimension when reflector norm is zero");
    {
        int m = 1;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        double _Complex storage[9] = {0.0};
        double _Complex original[3] = {make_complex(5.0, 0.0), make_complex(0.0, 0.0), make_complex(0.0, 0.0)};
        double _Complex tau[1] = {make_complex(-3.0, 1.0)};
        double _Complex work[3] = {make_complex(0.0, 0.0), make_complex(0.0, 0.0), make_complex(0.0, 0.0)};
        int info = -1;

        initialize_storage(storage, lda, n, 110.0, 210.0);
        load_active_matrix(storage, lda, m, n, original);

        zgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgelqf_ succeeds on axis-aligned row");
        assert_guard_rows_unchanged(storage, lda, n, 110.0, 210.0, "axis-aligned guard rows remain unchanged");
        assert_active_matrix_equals(storage, lda, m, n, original, 0.0, "axis-aligned row stays unchanged");
        ASSERT_EQ_DBL(creal(tau[0]), 0.0, 0.0, "zgelqf_ emits zero real tau for an axis-aligned row");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.0, 0.0, "zgelqf_ emits zero imaginary tau for an axis-aligned row");
    }

    TEST_CASE("Workspace query reports minimal size and preserves non-unit layout storage");
    {
        int m = 1;
        int n = 2;
        int lda = 3;
        int lwork = -1;
        double _Complex storage[6] = {0.0};
        double _Complex original[2] = {make_complex(8.0, 0.0), make_complex(0.0, 0.0)};
        double _Complex tau[1] = {make_complex(13.0, 1.0)};
        double _Complex work[1] = {make_complex(-9.0, -4.0)};
        int info = -1;

        initialize_storage(storage, lda, n, 120.0, 220.0);
        load_active_matrix(storage, lda, m, n, original);

        zgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgelqf_ workspace query succeeds");
        ASSERT_EQ_DBL(creal(work[0]), 1.0, 0.0, "zgelqf_ reports minimal workspace size real part");
        ASSERT_EQ_DBL(cimag(work[0]), 0.0, 0.0, "zgelqf_ reports minimal workspace size imaginary part");
        ASSERT_EQ_DBL(creal(tau[0]), 13.0, 0.0, "workspace query preserves tau real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 1.0, 0.0, "workspace query preserves tau imaginary part");
        assert_guard_rows_unchanged(storage, lda, n, 120.0, 220.0, "workspace query preserves guard rows");
        assert_active_matrix_equals(storage, lda, m, n, original, 0.0, "workspace query preserves active matrix");
    }

    TEST_CASE("Quick return with zero rows preserves non-unit layout sentinels");
    {
        int m = 0;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        double _Complex storage[9] = {0.0};
        double _Complex tau[1] = {make_complex(9.0, -2.0)};
        double _Complex work[3] = {make_complex(0.0, 0.0), make_complex(0.0, 0.0), make_complex(0.0, 0.0)};
        int info = -1;

        initialize_storage(storage, lda, n, 130.0, 230.0);

        zgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "zgelqf_ quick return with zero rows succeeds");
        ASSERT_EQ_DBL(creal(tau[0]), 9.0, 0.0, "quick return preserves tau real part");
        ASSERT_EQ_DBL(cimag(tau[0]), -2.0, 0.0, "quick return preserves tau imaginary part");
        assert_guard_rows_unchanged(storage, lda, n, 130.0, 230.0, "quick return preserves guard rows");
    }

    TEST_CASE("Rejects invalid lda without touching non-unit layout storage");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int storage_ld = 4;
        double _Complex storage[8] = {0.0};
        double _Complex original[4] = {make_complex(1.0, 0.0), make_complex(2.0, 0.0), make_complex(3.0, 0.0),
                                       make_complex(4.0, 0.0)};
        double _Complex tau[2] = {make_complex(9.0, 1.0), make_complex(10.0, -1.0)};
        double _Complex work[2] = {make_complex(0.0, 0.0), make_complex(0.0, 0.0)};
        int info = -1;

        initialize_storage(storage, storage_ld, n, 140.0, 240.0);
        load_active_matrix(storage, storage_ld, m, n, original);

        zgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -4, "zgelqf_ reports invalid lda");
        ASSERT_EQ_DBL(creal(tau[0]), 9.0, 0.0, "invalid lda preserves tau[0] real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 1.0, 0.0, "invalid lda preserves tau[0] imaginary part");
        ASSERT_EQ_DBL(creal(tau[1]), 10.0, 0.0, "invalid lda preserves tau[1] real part");
        ASSERT_EQ_DBL(cimag(tau[1]), -1.0, 0.0, "invalid lda preserves tau[1] imaginary part");
        assert_guard_rows_unchanged(storage, storage_ld, n, 140.0, 240.0, "invalid lda preserves guard rows");
        assert_active_matrix_equals(storage, storage_ld, m, n, original, 0.0, "invalid lda preserves active matrix");
    }

    TEST_CASE("Rejects negative n without touching non-unit layout storage");
    {
        int m = 1;
        int n = -1;
        int lda = 3;
        int lwork = 1;
        double _Complex storage[3] = {0.0};
        double _Complex original[1] = {make_complex(6.0, 0.0)};
        double _Complex tau[1] = {make_complex(11.0, 0.5)};
        double _Complex work[1] = {make_complex(0.0, 0.0)};
        int info = -1;

        initialize_storage(storage, lda, 1, 150.0, 250.0);
        load_active_matrix(storage, lda, m, 1, original);

        zgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, "zgelqf_ reports negative n");
        ASSERT_EQ_DBL(creal(tau[0]), 11.0, 0.0, "negative n preserves tau real part");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.5, 0.0, "negative n preserves tau imaginary part");
        assert_guard_rows_unchanged(storage, lda, 1, 150.0, 250.0, "negative n preserves guard rows");
        assert_active_matrix_equals(storage, lda, m, 1, original, 0.0, "negative n preserves active matrix");
    }
}

int main(void) {
    srand(42);
    test_zgelqf_basic();
    print_test_summary("zgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
