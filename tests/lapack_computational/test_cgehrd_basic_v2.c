/* Test for cgehrd_ v2 */
#include "../test_common.h"
#include <blas_reference.h>

#define IDX(row, col, ld) ((row) + ((col) * (ld)))

static float _Complex make_complexf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void build_explicit_result(const float _Complex *input, float _Complex tau, float _Complex v2,
                                  float _Complex *result) {
    const int n = 3;
    float _Complex q[9] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                           0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                           0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
    float _Complex tmp[9];
    float _Complex v[2] = {1.0F + (0.0F * _Complex_I), v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[IDX(row + 1, col + 1, n)] -= tau * v[row] * conjf(v[col]);
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float _Complex sum = 0.0F + (0.0F * _Complex_I);
            for (int inner = 0; inner < n; ++inner) {
                sum += q[IDX(row, inner, n)] * input[IDX(inner, col, n)];
            }
            tmp[IDX(row, col, n)] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float _Complex sum = 0.0F + (0.0F * _Complex_I);
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[IDX(row, inner, n)] * conjf(q[IDX(col, inner, n)]);
            }
            result[IDX(row, col, n)] = sum;
        }
    }
}

static void initialize_storage(float _Complex *storage, int lda, int n, float top_base, float bottom_base) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            storage[IDX(row, col, lda)] = make_complexf(-500.0F - (float)((10 * col) + row), 50.0F + (float)row);
        }
        storage[IDX(0, col, lda)] = make_complexf(top_base + (float)col, 0.25F * (float)(col + 1));
        storage[IDX(lda - 1, col, lda)] = make_complexf(bottom_base + (float)col, -0.5F * (float)(col + 1));
    }
}

static void load_active_matrix(float _Complex *storage, int lda, int n, const float _Complex *values) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            storage[IDX(row + 1, col, lda)] = values[IDX(row, col, n)];
        }
    }
}

static void assert_guard_rows_unchanged(const float _Complex *storage, int lda, int n, float top_base,
                                        float bottom_base) {
    for (int col = 0; col < n; ++col) {
        ASSERT_EQ_FLT(crealf(storage[IDX(0, col, lda)]), top_base + (float)col, 1.0e-6F,
                      "cgehrd_ top guard row real unchanged");
        ASSERT_EQ_FLT(cimagf(storage[IDX(0, col, lda)]), 0.25F * (float)(col + 1), 1.0e-6F,
                      "cgehrd_ top guard row imag unchanged");
        ASSERT_EQ_FLT(crealf(storage[IDX(lda - 1, col, lda)]), bottom_base + (float)col, 1.0e-6F,
                      "cgehrd_ bottom guard row real unchanged");
        ASSERT_EQ_FLT(cimagf(storage[IDX(lda - 1, col, lda)]), -0.5F * (float)(col + 1), 1.0e-6F,
                      "cgehrd_ bottom guard row imag unchanged");
    }
}

static void assert_active_matrix_unchanged(const float _Complex *a, int lda, int n, const float _Complex *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            ASSERT_EQ_FLT(crealf(a[IDX(row, col, lda)]), crealf(expected[IDX(row, col, n)]), 1.0e-6F,
                          "cgehrd_ active matrix real unchanged");
            ASSERT_EQ_FLT(cimagf(a[IDX(row, col, lda)]), cimagf(expected[IDX(row, col, n)]), 1.0e-6F,
                          "cgehrd_ active matrix imag unchanged");
        }
    }
}

static void test_cgehrd_basic_v2(void) {
    TEST_SUITE("cgehrd_ basic v2");

    TEST_CASE("offset non-unit leading dimension matches explicit transform and preserves guard rows");
    {
        const float top_base = 90.0F;
        const float bottom_base = 190.0F;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 5;
        int lwork = 64;
        float _Complex storage[15];
        float _Complex original[9] = {
            make_complexf(4.0F, 0.0F),  make_complexf(3.0F, -1.0F), make_complexf(1.0F, 2.0F),
            make_complexf(2.0F, 1.0F),  make_complexf(5.0F, 0.0F),  make_complexf(6.0F, -1.0F),
            make_complexf(7.0F, -2.0F), make_complexf(8.0F, 1.0F),  make_complexf(9.0F, 0.0F)};
        float _Complex expected[9];
        float _Complex tau[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex work[64] = {0.0F + (0.0F * _Complex_I)};
        int info = -1;
        float _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        cgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "cgehrd_ offset non-unit leading dimension info");
        ASSERT_TRUE((crealf(tau[0]) != 0.0F) || (cimagf(tau[0]) != 0.0F),
                    "cgehrd_ offset non-unit leading dimension generates reflector");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);

        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_FLT(crealf(a[IDX(row, col, lda)]), crealf(expected[IDX(row, col, n)]), 2.0e-4F,
                                  "cgehrd_ offset non-unit leading dimension real matches explicit transform");
                    ASSERT_EQ_FLT(cimagf(a[IDX(row, col, lda)]), cimagf(expected[IDX(row, col, n)]), 2.0e-4F,
                                  "cgehrd_ offset non-unit leading dimension imag matches explicit transform");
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
        float _Complex storage[24];
        float _Complex original[16] = {
            make_complexf(4.0F, 0.0F),   make_complexf(1.0F, -1.0F),  make_complexf(-2.0F, 0.5F),
            make_complexf(3.0F, 2.0F),   make_complexf(5.0F, 1.5F),   make_complexf(6.0F, 0.0F),
            make_complexf(7.0F, -0.5F),  make_complexf(8.0F, 1.0F),   make_complexf(9.0F, -2.0F),
            make_complexf(-1.0F, 0.75F), make_complexf(2.0F, 1.25F),  make_complexf(4.0F, -1.5F),
            make_complexf(-3.0F, 0.0F),  make_complexf(5.0F, -0.25F), make_complexf(6.0F, 0.5F),
            make_complexf(7.0F, 1.5F)};
        float _Complex tau[3] = {make_complexf(-1.0F, 0.5F), make_complexf(-2.0F, 1.0F), make_complexf(-3.0F, 1.5F)};
        float _Complex work[64] = {0.0F + (0.0F * _Complex_I)};
        int info = -1;
        float _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        cgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgehrd_ narrow active subset info");
        ASSERT_EQ_FLT(crealf(tau[0]), -1.0F, 1.0e-6F, "cgehrd_ narrow active subset leaves tau[0] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.5F, 1.0e-6F, "cgehrd_ narrow active subset leaves tau[0] imag unchanged");
        ASSERT_EQ_FLT(crealf(tau[1]), -2.0F, 1.0e-6F, "cgehrd_ narrow active subset leaves tau[1] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[1]), 1.0F, 1.0e-6F, "cgehrd_ narrow active subset leaves tau[1] imag unchanged");
        ASSERT_EQ_FLT(crealf(tau[2]), -3.0F, 1.0e-6F, "cgehrd_ narrow active subset leaves tau[2] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[2]), 1.5F, 1.0e-6F, "cgehrd_ narrow active subset leaves tau[2] imag unchanged");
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
        float _Complex storage[4];
        float _Complex original[1] = {make_complexf(6.0F, -1.0F)};
        float _Complex tau[1] = {make_complexf(-7.0F, 0.5F)};
        float _Complex work[1] = {make_complexf(-8.0F, 1.0F)};
        int info = -1;
        float _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        cgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgehrd_ unit-order quick return info");
        ASSERT_EQ_FLT(crealf(tau[0]), -7.0F, 1.0e-6F, "cgehrd_ unit-order quick return leaves tau real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[0]), 0.5F, 1.0e-6F, "cgehrd_ unit-order quick return leaves tau imag unchanged");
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
        float _Complex storage[24];
        float _Complex original[16] = {
            make_complexf(3.0F, 0.5F),  make_complexf(-1.0F, 1.0F),   make_complexf(2.0F, -0.5F),
            make_complexf(4.0F, 0.25F), make_complexf(5.0F, -1.0F),   make_complexf(7.0F, 0.0F),
            make_complexf(1.0F, 0.75F), make_complexf(-2.0F, -0.25F), make_complexf(6.0F, 1.5F),
            make_complexf(8.0F, -0.5F), make_complexf(0.5F, 0.5F),    make_complexf(9.0F, -1.25F),
            make_complexf(-3.0F, 0.0F), make_complexf(2.5F, 1.0F),    make_complexf(10.0F, 0.5F),
            make_complexf(11.0F, -1.5F)};
        float _Complex tau[3] = {make_complexf(1.5F, -0.25F), make_complexf(2.5F, -0.5F), make_complexf(3.5F, -0.75F)};
        float _Complex work[64] = {0.0F + (0.0F * _Complex_I)};
        int info = -1;
        float _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        cgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "cgehrd_ trailing active subset info");
        ASSERT_EQ_FLT(crealf(tau[0]), 1.5F, 1.0e-6F, "cgehrd_ trailing active subset leaves tau[0] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[0]), -0.25F, 1.0e-6F, "cgehrd_ trailing active subset leaves tau[0] imag unchanged");
        ASSERT_EQ_FLT(crealf(tau[1]), 2.5F, 1.0e-6F, "cgehrd_ trailing active subset leaves tau[1] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[1]), -0.5F, 1.0e-6F, "cgehrd_ trailing active subset leaves tau[1] imag unchanged");
        ASSERT_EQ_FLT(crealf(tau[2]), 3.5F, 1.0e-6F, "cgehrd_ trailing active subset leaves tau[2] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[2]), -0.75F, 1.0e-6F, "cgehrd_ trailing active subset leaves tau[2] imag unchanged");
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
        float _Complex storage[24];
        float _Complex original[16] = {
            make_complexf(2.0F, -0.5F), make_complexf(0.5F, 1.0F),   make_complexf(-1.0F, 0.25F),
            make_complexf(4.0F, -1.0F), make_complexf(5.0F, 0.5F),   make_complexf(1.5F, -1.5F),
            make_complexf(6.0F, 2.0F),  make_complexf(-2.0F, 0.0F),  make_complexf(7.0F, -0.75F),
            make_complexf(3.0F, 1.25F), make_complexf(8.0F, 0.5F),   make_complexf(0.0F, 2.0F),
            make_complexf(9.0F, -1.5F), make_complexf(-4.0F, 0.75F), make_complexf(10.0F, 0.0F),
            make_complexf(2.5F, -0.5F)};
        float _Complex tau[3] = {make_complexf(7.0F, -1.0F), make_complexf(8.0F, -0.5F), make_complexf(9.0F, 0.25F)};
        float _Complex work[64] = {0.0F + (0.0F * _Complex_I)};
        int info = 0;
        float _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        cgehrd_(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

        ASSERT_EQ_INT(info, -3, "cgehrd_ invalid active subset reports ihi error");
        ASSERT_EQ_FLT(crealf(tau[0]), 7.0F, 1.0e-6F, "cgehrd_ invalid active subset leaves tau[0] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[0]), -1.0F, 1.0e-6F, "cgehrd_ invalid active subset leaves tau[0] imag unchanged");
        ASSERT_EQ_FLT(crealf(tau[1]), 8.0F, 1.0e-6F, "cgehrd_ invalid active subset leaves tau[1] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[1]), -0.5F, 1.0e-6F, "cgehrd_ invalid active subset leaves tau[1] imag unchanged");
        ASSERT_EQ_FLT(crealf(tau[2]), 9.0F, 1.0e-6F, "cgehrd_ invalid active subset leaves tau[2] real unchanged");
        ASSERT_EQ_FLT(cimagf(tau[2]), 0.25F, 1.0e-6F, "cgehrd_ invalid active subset leaves tau[2] imag unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }
}

int main(void) {
    test_cgehrd_basic_v2();
    print_test_summary("cgehrd_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef IDX