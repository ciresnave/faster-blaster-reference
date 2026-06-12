/* Deterministic tests for cgelqf_. */
#include "../test_common.h"
#include <blas_reference.h>

#define IDX(row, col, ld) ((row) + ((col) * (ld)))

static float _Complex make_complexf(float real, float imag) {
    return real + (imag * _Complex_I);
}

static void initialize_storage(float _Complex *storage, int storage_ld, int ncols, float top_base, float bottom_base) {
    for (int col = 0; col < ncols; ++col) {
        storage[IDX(0, col, storage_ld)] = make_complexf(top_base + (float)col, 0.25F * (float)(col + 1));
        storage[IDX(storage_ld - 1, col, storage_ld)] =
            make_complexf(bottom_base + (float)col, -0.5F * (float)(col + 1));
    }
}

static void load_active_matrix(float _Complex *storage, int storage_ld, int m, int ncols,
                               const float _Complex *values) {
    for (int col = 0; col < ncols; ++col) {
        for (int row = 0; row < m; ++row) {
            storage[IDX(row + 1, col, storage_ld)] = values[IDX(row, col, m)];
        }
    }
}

static void assert_guard_rows_unchanged(const float _Complex *storage, int storage_ld, int ncols, float top_base,
                                        float bottom_base, const char *label) {
    for (int col = 0; col < ncols; ++col) {
        float _Complex top_expected = make_complexf(top_base + (float)col, 0.25F * (float)(col + 1));
        float _Complex bottom_expected = make_complexf(bottom_base + (float)col, -0.5F * (float)(col + 1));
        ASSERT_EQ_FLT(crealf(storage[IDX(0, col, storage_ld)]), crealf(top_expected), 0.0F, label);
        ASSERT_EQ_FLT(cimagf(storage[IDX(0, col, storage_ld)]), cimagf(top_expected), 0.0F, label);
        ASSERT_EQ_FLT(crealf(storage[IDX(storage_ld - 1, col, storage_ld)]), crealf(bottom_expected), 0.0F, label);
        ASSERT_EQ_FLT(cimagf(storage[IDX(storage_ld - 1, col, storage_ld)]), cimagf(bottom_expected), 0.0F, label);
    }
}

static void assert_active_matrix_equals(const float _Complex *storage, int storage_ld, int m, int ncols,
                                        const float _Complex *expected, float tol, const char *label) {
    for (int col = 0; col < ncols; ++col) {
        for (int row = 0; row < m; ++row) {
            ASSERT_EQ_FLT(crealf(storage[IDX(row + 1, col, storage_ld)]), crealf(expected[IDX(row, col, m)]), tol,
                          label);
            ASSERT_EQ_FLT(cimagf(storage[IDX(row + 1, col, storage_ld)]), cimagf(expected[IDX(row, col, m)]), tol,
                          label);
        }
    }
}

static void test_cgelqf_basic(void) {
    TEST_SUITE("cgelqf_ basic");

    TEST_CASE("Factors one row with offset non-unit leading dimension");
    {
        int m = 1;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        float _Complex storage[9] = {0.0F};
        float _Complex original[3] = {make_complexf(3.0F, 0.0F), make_complexf(4.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        float _Complex expected[3] = {make_complexf(-5.0F, 0.0F), make_complexf(0.5F, 0.0F), make_complexf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_complexf(-7.0F, 2.0F)};
        float _Complex work[3] = {make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        int info = -1;

        initialize_storage(storage, lda, n, 100.0F, 200.0F);
        load_active_matrix(storage, lda, m, n, original);

        cgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgelqf_ succeeds on offset storage");
        assert_guard_rows_unchanged(storage, lda, n, 100.0F, 200.0F, "guard rows remain unchanged");
        assert_active_matrix_equals(storage, lda, m, n, expected, 1.0e-5F,
                                    "offset factorization matches expected values");
        ASSERT_EQ_FLT(crealf(tau[0]), 1.6F, 1.0e-5F, "cgelqf_ computes expected real tau on offset storage");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 1.0e-5F, "cgelqf_ computes zero imaginary tau on offset storage");
    }

    TEST_CASE("Leaves axis-aligned row unchanged with non-unit leading dimension when reflector norm is zero");
    {
        int m = 1;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        float _Complex storage[9] = {0.0F};
        float _Complex original[3] = {make_complexf(5.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_complexf(-3.0F, 1.0F)};
        float _Complex work[3] = {make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        int info = -1;

        initialize_storage(storage, lda, n, 110.0F, 210.0F);
        load_active_matrix(storage, lda, m, n, original);

        cgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgelqf_ succeeds on axis-aligned row");
        assert_guard_rows_unchanged(storage, lda, n, 110.0F, 210.0F, "axis-aligned guard rows remain unchanged");
        assert_active_matrix_equals(storage, lda, m, n, original, 0.0F, "axis-aligned row stays unchanged");
        ASSERT_EQ_FLT(crealf(tau[0]), 0.0F, 0.0F, "cgelqf_ emits zero real tau for an axis-aligned row");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.0F, 0.0F, "cgelqf_ emits zero imaginary tau for an axis-aligned row");
    }

    TEST_CASE("Workspace query reports minimal size and preserves non-unit layout storage");
    {
        int m = 1;
        int n = 2;
        int lda = 3;
        int lwork = -1;
        float _Complex storage[6] = {0.0F};
        float _Complex original[2] = {make_complexf(8.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        float _Complex tau[1] = {make_complexf(13.0F, 1.0F)};
        float _Complex work[1] = {make_complexf(-9.0F, -4.0F)};
        int info = -1;

        initialize_storage(storage, lda, n, 120.0F, 220.0F);
        load_active_matrix(storage, lda, m, n, original);

        cgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgelqf_ workspace query succeeds");
        ASSERT_EQ_FLT(crealf(work[0]), 1.0F, 0.0F, "cgelqf_ reports minimal workspace size real part");
        ASSERT_EQ_FLT(cimagf(work[0]), 0.0F, 0.0F, "cgelqf_ reports minimal workspace size imaginary part");
        ASSERT_EQ_FLT(crealf(tau[0]), 13.0F, 0.0F, "workspace query preserves tau real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 1.0F, 0.0F, "workspace query preserves tau imaginary part");
        assert_guard_rows_unchanged(storage, lda, n, 120.0F, 220.0F, "workspace query preserves guard rows");
        assert_active_matrix_equals(storage, lda, m, n, original, 0.0F, "workspace query preserves active matrix");
    }

    TEST_CASE("Quick return with zero rows preserves non-unit layout sentinels");
    {
        int m = 0;
        int n = 3;
        int lda = 3;
        int lwork = 3;
        float _Complex storage[9] = {0.0F};
        float _Complex tau[1] = {make_complexf(9.0F, -2.0F)};
        float _Complex work[3] = {make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        int info = -1;

        initialize_storage(storage, lda, n, 130.0F, 230.0F);

        cgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgelqf_ quick return with zero rows succeeds");
        ASSERT_EQ_FLT(crealf(tau[0]), 9.0F, 0.0F, "quick return preserves tau real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), -2.0F, 0.0F, "quick return preserves tau imaginary part");
        assert_guard_rows_unchanged(storage, lda, n, 130.0F, 230.0F, "quick return preserves guard rows");
    }

    TEST_CASE("Rejects invalid lda without touching non-unit layout storage");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int lwork = 2;
        int storage_ld = 4;
        float _Complex storage[8] = {0.0F};
        float _Complex original[4] = {make_complexf(1.0F, 0.0F), make_complexf(2.0F, 0.0F), make_complexf(3.0F, 0.0F),
                                      make_complexf(4.0F, 0.0F)};
        float _Complex tau[2] = {make_complexf(9.0F, 1.0F), make_complexf(10.0F, -1.0F)};
        float _Complex work[2] = {make_complexf(0.0F, 0.0F), make_complexf(0.0F, 0.0F)};
        int info = -1;

        initialize_storage(storage, storage_ld, n, 140.0F, 240.0F);
        load_active_matrix(storage, storage_ld, m, n, original);

        cgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -4, "cgelqf_ reports invalid lda");
        ASSERT_EQ_FLT(crealf(tau[0]), 9.0F, 0.0F, "invalid lda preserves tau[0] real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 1.0F, 0.0F, "invalid lda preserves tau[0] imaginary part");
        ASSERT_EQ_FLT(crealf(tau[1]), 10.0F, 0.0F, "invalid lda preserves tau[1] real part");
        ASSERT_EQ_FLT(cimagf(tau[1]), -1.0F, 0.0F, "invalid lda preserves tau[1] imaginary part");
        assert_guard_rows_unchanged(storage, storage_ld, n, 140.0F, 240.0F, "invalid lda preserves guard rows");
        assert_active_matrix_equals(storage, storage_ld, m, n, original, 0.0F, "invalid lda preserves active matrix");
    }

    TEST_CASE("Rejects negative n without touching non-unit layout storage");
    {
        int m = 1;
        int n = -1;
        int lda = 3;
        int lwork = 1;
        float _Complex storage[3] = {0.0F};
        float _Complex original[1] = {make_complexf(6.0F, 0.0F)};
        float _Complex tau[1] = {make_complexf(11.0F, 0.5F)};
        float _Complex work[1] = {make_complexf(0.0F, 0.0F)};
        int info = -1;

        initialize_storage(storage, lda, 1, 150.0F, 250.0F);
        load_active_matrix(storage, lda, m, 1, original);

        cgelqf_(&m, &n, &storage[1], &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -2, "cgelqf_ reports negative n");
        ASSERT_EQ_FLT(crealf(tau[0]), 11.0F, 0.0F, "negative n preserves tau real part");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.5F, 0.0F, "negative n preserves tau imaginary part");
        assert_guard_rows_unchanged(storage, lda, 1, 150.0F, 250.0F, "negative n preserves guard rows");
        assert_active_matrix_equals(storage, lda, m, 1, original, 0.0F, "negative n preserves active matrix");
    }
}

int main(void) {
    srand(42);
    test_cgelqf_basic();
    print_test_summary("cgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
