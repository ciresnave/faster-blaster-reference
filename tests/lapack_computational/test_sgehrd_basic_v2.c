/* Test for sgehrd_ v2 */
#include "../test_common.h"
#include <blas_reference.h>

#define IDX(row, col, ld) ((row) + ((col) * (ld)))

static void build_explicit_result(const float *input, float tau, float v2, float *result) {
    const int n = 3;
    float q[9] = {1.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F, 0.0F, 0.0F, 1.0F};
    float tmp[9];
    float v[2] = {1.0F, v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[IDX(row + 1, col + 1, n)] -= tau * v[row] * v[col];
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float sum = 0.0F;
            for (int inner = 0; inner < n; ++inner) {
                sum += q[IDX(row, inner, n)] * input[IDX(inner, col, n)];
            }
            tmp[IDX(row, col, n)] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float sum = 0.0F;
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[IDX(row, inner, n)] * q[IDX(inner, col, n)];
            }
            result[IDX(row, col, n)] = sum;
        }
    }
}

static void initialize_storage(float *storage, int lda, int n, float top_base, float bottom_base) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            storage[IDX(row, col, lda)] = -500.0F - (float)((10 * col) + row);
        }
        storage[IDX(0, col, lda)] = top_base + (float)col;
        storage[IDX(lda - 1, col, lda)] = bottom_base + (float)col;
    }
}

static void load_active_matrix(float *storage, int lda, int n, const float *values) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            storage[IDX(row + 1, col, lda)] = values[IDX(row, col, n)];
        }
    }
}

static void assert_guard_rows_unchanged(const float *storage, int lda, int n, float top_base, float bottom_base) {
    for (int col = 0; col < n; ++col) {
        ASSERT_EQ_FLT(storage[IDX(0, col, lda)], top_base + (float)col, 1.0e-6F, "sgehrd_ top guard row unchanged");
        ASSERT_EQ_FLT(storage[IDX(lda - 1, col, lda)], bottom_base + (float)col, 1.0e-6F,
                      "sgehrd_ bottom guard row unchanged");
    }
}

static void assert_active_matrix_unchanged(const float *a, int lda, int n, const float *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            ASSERT_EQ_FLT(a[IDX(row, col, lda)], expected[IDX(row, col, n)], 1.0e-6F,
                          "sgehrd_ active matrix unchanged");
        }
    }
}

static void test_sgehrd_basic_v2(void) {
    TEST_SUITE("sgehrd_ basic v2");

    TEST_CASE("offset non-unit leading dimension matches explicit transform and preserves guard rows");
    {
        const float top_base = 90.0F;
        const float bottom_base = 190.0F;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 5;
        int lwork = 64;
        float storage[15];
        float original[9] = {4.0F, 3.0F, 1.0F, 2.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F};
        float expected[9];
        float tau[2] = {0.0F, 0.0F};
        float work[64] = {0.0F};
        int info = -1;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "sgehrd_ offset non-unit leading dimension info");
        ASSERT_TRUE(tau[0] != 0.0F, "sgehrd_ offset non-unit leading dimension generates reflector");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);

        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_FLT(a[IDX(row, col, lda)], expected[IDX(row, col, n)], 1.0e-4F,
                                  "sgehrd_ offset non-unit leading dimension matches explicit transform");
                }
            }
        }
    }

    TEST_CASE("offset non-unit leading dimension with narrow active subset leaves matrix unchanged");
    {
        const float top_base = 290.0F;
        const float bottom_base = 390.0F;
        int n = 4;
        int ilo = 2;
        int ihi = 3;
        int lda = 6;
        int lwork = 64;
        float storage[24];
        float original[16] = {4.0F, 1.0F,  -2.0F, 3.0F, 5.0F,  6.0F, 7.0F, 8.0F,
                              9.0F, -1.0F, 2.0F,  4.0F, -3.0F, 5.0F, 6.0F, 7.0F};
        float tau[3] = {-1.0F, -2.0F, -3.0F};
        float work[64] = {0.0F};
        int info = -1;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgehrd_ narrow active subset info");
        ASSERT_EQ_FLT(tau[0], -1.0F, 1.0e-6F, "sgehrd_ narrow active subset leaves tau[0] unchanged");
        ASSERT_EQ_FLT(tau[1], -2.0F, 1.0e-6F, "sgehrd_ narrow active subset leaves tau[1] unchanged");
        ASSERT_EQ_FLT(tau[2], -3.0F, 1.0e-6F, "sgehrd_ narrow active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension quick return on unit-order matrix leaves sentinels unchanged");
    {
        const float top_base = 410.0F;
        const float bottom_base = 510.0F;
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 4;
        int lwork = 1;
        float storage[4];
        float original[1] = {6.0F};
        float tau[1] = {-7.0F};
        float work[1] = {-8.0F};
        int info = -1;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgehrd_ unit-order quick return info");
        ASSERT_EQ_FLT(tau[0], -7.0F, 1.0e-6F, "sgehrd_ unit-order quick return leaves tau unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension with trailing active subset leaves matrix unchanged");
    {
        const float top_base = 610.0F;
        const float bottom_base = 710.0F;
        int n = 4;
        int ilo = 3;
        int ihi = 4;
        int lda = 6;
        int lwork = 64;
        float storage[24];
        float original[16] = {3.0F, -1.0F, 2.0F, 4.0F, 5.0F,  7.0F, 1.0F,  -2.0F,
                              6.0F, 8.0F,  0.5F, 9.0F, -3.0F, 2.5F, 10.0F, 11.0F};
        float tau[3] = {1.5F, 2.5F, 3.5F};
        float work[64] = {0.0F};
        int info = -1;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "sgehrd_ trailing active subset info");
        ASSERT_EQ_FLT(tau[0], 1.5F, 1.0e-6F, "sgehrd_ trailing active subset leaves tau[0] unchanged");
        ASSERT_EQ_FLT(tau[1], 2.5F, 1.0e-6F, "sgehrd_ trailing active subset leaves tau[1] unchanged");
        ASSERT_EQ_FLT(tau[2], 3.5F, 1.0e-6F, "sgehrd_ trailing active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension rejects invalid active subset");
    {
        const float top_base = 490.0F;
        const float bottom_base = 590.0F;
        int n = 4;
        int ilo = 3;
        int ihi = 2;
        int lda = 6;
        int lwork = 64;
        float storage[24];
        float original[16] = {2.0F, 0.5F, -1.0F, 4.0F, 5.0F, 1.5F,  6.0F,  -2.0F,
                              7.0F, 3.0F, 8.0F,  0.0F, 9.0F, -4.0F, 10.0F, 2.5F};
        float tau[3] = {7.0F, 8.0F, 9.0F};
        float work[64] = {0.0F};
        int info = 0;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -3, "sgehrd_ invalid active subset reports ihi error");
        ASSERT_EQ_FLT(tau[0], 7.0F, 1.0e-6F, "sgehrd_ invalid active subset leaves tau[0] unchanged");
        ASSERT_EQ_FLT(tau[1], 8.0F, 1.0e-6F, "sgehrd_ invalid active subset leaves tau[1] unchanged");
        ASSERT_EQ_FLT(tau[2], 9.0F, 1.0e-6F, "sgehrd_ invalid active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }
}

int main(void) {
    test_sgehrd_basic_v2();
    print_test_summary("sgehrd_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef IDX