/* Test for sgehd2_ v2 */
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>

static void build_explicit_result(const float *input, float tau, float v2, float *result) {
    const int n = 3;
    float q[9] = {1.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 1.0f};
    float tmp[9];
    float v[2] = {1.0f, v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * n] -= tau * v[row] * v[col];
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float sum = 0.0f;
            for (int inner = 0; inner < n; ++inner) {
                sum += q[row + inner * n] * input[inner + col * n];
            }
            tmp[row + col * n] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float sum = 0.0f;
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[row + inner * n] * q[inner + col * n];
            }
            result[row + col * n] = sum;
        }
    }
}

static void initialize_storage(float *storage, int lda, int n, float top_base, float bottom_base) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            storage[row + col * lda] = -500.0f - (float)(10 * col + row);
        }
        storage[col * lda] = top_base + (float)col;
        storage[(lda - 1) + col * lda] = bottom_base + (float)col;
    }
}

static void load_active_matrix(float *storage, int lda, int n, const float *values) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            storage[1 + row + col * lda] = values[row + col * n];
        }
    }
}

static void assert_guard_rows_unchanged(const float *storage, int lda, int n, float top_base, float bottom_base) {
    for (int col = 0; col < n; ++col) {
        ASSERT_EQ_FLT(storage[col * lda], top_base + (float)col, 1.0e-6f, "sgehd2_ top guard row unchanged");
        ASSERT_EQ_FLT(storage[(lda - 1) + col * lda], bottom_base + (float)col, 1.0e-6f,
                      "sgehd2_ bottom guard row unchanged");
    }
}

static void assert_active_matrix_unchanged(const float *a, int lda, int n, const float *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            ASSERT_EQ_FLT(a[row + col * lda], expected[row + col * n], 1.0e-6f, "sgehd2_ active matrix unchanged");
        }
    }
}

static void test_sgehd2_basic_v2(void) {
    TEST_SUITE("sgehd2_ basic v2");

    TEST_CASE("offset non-unit leading dimension matches explicit transform and preserves guard rows");
    {
        const float top_base = 90.0f;
        const float bottom_base = 190.0f;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 5;
        float storage[15];
        float original[9] = {4.0f, 3.0f, 1.0f, 2.0f, 5.0f, 6.0f, 7.0f, 8.0f, 9.0f};
        float expected[9];
        float tau[2] = {0.0f, 0.0f};
        float work[3] = {0.0f, 0.0f, 0.0f};
        int info = -1;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "sgehd2_ offset non-unit leading dimension info");
        ASSERT_TRUE(fabsf(tau[0]) > 0.0f, "sgehd2_ offset non-unit leading dimension generates reflector");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);

        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_FLT(a[row + col * lda], expected[row + col * n], 1.0e-4f,
                                  "sgehd2_ offset non-unit leading dimension matches explicit transform");
                }
            }
        }
    }

    TEST_CASE("offset non-unit leading dimension with narrow active subset leaves matrix unchanged");
    {
        const float top_base = 290.0f;
        const float bottom_base = 390.0f;
        int n = 4;
        int ilo = 2;
        int ihi = 3;
        int lda = 6;
        float storage[24];
        float original[16] = {4.0f, 1.0f,  -2.0f, 3.0f, 5.0f,  6.0f, 7.0f, 8.0f,
                              9.0f, -1.0f, 2.0f,  4.0f, -3.0f, 5.0f, 6.0f, 7.0f};
        float tau[3] = {-1.0f, -2.0f, -3.0f};
        float work[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        int info = -1;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "sgehd2_ narrow active subset info");
        ASSERT_EQ_FLT(tau[0], -1.0f, 1.0e-6f, "sgehd2_ narrow active subset leaves tau[0] unchanged");
        ASSERT_EQ_FLT(tau[1], -2.0f, 1.0e-6f, "sgehd2_ narrow active subset leaves tau[1] unchanged");
        ASSERT_EQ_FLT(tau[2], -3.0f, 1.0e-6f, "sgehd2_ narrow active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension quick return on unit-order matrix leaves sentinels unchanged");
    {
        const float top_base = 410.0f;
        const float bottom_base = 510.0f;
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 4;
        float storage[4];
        float original[1] = {6.0f};
        float tau[1] = {-7.0f};
        float work[1] = {-8.0f};
        int info = -1;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "sgehd2_ unit-order quick return info");
        ASSERT_EQ_FLT(tau[0], -7.0f, 1.0e-6f, "sgehd2_ unit-order quick return leaves tau unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension with trailing active subset leaves matrix unchanged");
    {
        const float top_base = 610.0f;
        const float bottom_base = 710.0f;
        int n = 4;
        int ilo = 3;
        int ihi = 4;
        int lda = 6;
        float storage[24];
        float original[16] = {3.0f, -1.0f, 2.0f, 4.0f, 5.0f,  7.0f, 1.0f,  -2.0f,
                              6.0f, 8.0f,  0.5f, 9.0f, -3.0f, 2.5f, 10.0f, 11.0f};
        float tau[3] = {1.5f, 2.5f, 3.5f};
        float work[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        int info = -1;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "sgehd2_ trailing active subset info");
        ASSERT_EQ_FLT(tau[0], 1.5f, 1.0e-6f, "sgehd2_ trailing active subset leaves tau[0] unchanged");
        ASSERT_EQ_FLT(tau[1], 2.5f, 1.0e-6f, "sgehd2_ trailing active subset leaves tau[1] unchanged");
        ASSERT_EQ_FLT(tau[2], 3.5f, 1.0e-6f, "sgehd2_ trailing active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension rejects invalid active subset");
    {
        const float top_base = 490.0f;
        const float bottom_base = 590.0f;
        int n = 4;
        int ilo = 3;
        int ihi = 2;
        int lda = 6;
        float storage[24];
        float original[16] = {2.0f, 0.5f, -1.0f, 4.0f, 5.0f, 1.5f,  6.0f,  -2.0f,
                              7.0f, 3.0f, 8.0f,  0.0f, 9.0f, -4.0f, 10.0f, 2.5f};
        float tau[3] = {7.0f, 8.0f, 9.0f};
        float work[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        int info = 0;
        float *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        sgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, -3, "sgehd2_ invalid active subset reports ihi error");
        ASSERT_EQ_FLT(tau[0], 7.0f, 1.0e-6f, "sgehd2_ invalid active subset leaves tau[0] unchanged");
        ASSERT_EQ_FLT(tau[1], 8.0f, 1.0e-6f, "sgehd2_ invalid active subset leaves tau[1] unchanged");
        ASSERT_EQ_FLT(tau[2], 9.0f, 1.0e-6f, "sgehd2_ invalid active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }
}

int main(void) {
    test_sgehd2_basic_v2();
    print_test_summary("sgehd2_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}