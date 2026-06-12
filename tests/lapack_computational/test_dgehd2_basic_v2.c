/* Test for dgehd2_ v2 */
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>

static void build_explicit_result(const double *input, double tau, double v2, double *result) {
    const int n = 3;
    double q[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    double tmp[9];
    double v[2] = {1.0, v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * n] -= tau * v[row] * v[col];
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            double sum = 0.0;
            for (int inner = 0; inner < n; ++inner) {
                sum += q[row + inner * n] * input[inner + col * n];
            }
            tmp[row + col * n] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            double sum = 0.0;
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[row + inner * n] * q[inner + col * n];
            }
            result[row + col * n] = sum;
        }
    }
}

static void initialize_storage(double *storage, int lda, int n, double top_base, double bottom_base) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            storage[row + col * lda] = -500.0 - (double)(10 * col + row);
        }
        storage[col * lda] = top_base + (double)col;
        storage[(lda - 1) + col * lda] = bottom_base + (double)col;
    }
}

static void load_active_matrix(double *storage, int lda, int n, const double *values) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            storage[1 + row + col * lda] = values[row + col * n];
        }
    }
}

static void assert_guard_rows_unchanged(const double *storage, int lda, int n, double top_base, double bottom_base) {
    for (int col = 0; col < n; ++col) {
        ASSERT_EQ_DBL(storage[col * lda], top_base + (double)col, 1.0e-15, "dgehd2_ top guard row unchanged");
        ASSERT_EQ_DBL(storage[(lda - 1) + col * lda], bottom_base + (double)col, 1.0e-15,
                      "dgehd2_ bottom guard row unchanged");
    }
}

static void assert_active_matrix_unchanged(const double *a, int lda, int n, const double *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            ASSERT_EQ_DBL(a[row + col * lda], expected[row + col * n], 1.0e-15, "dgehd2_ active matrix unchanged");
        }
    }
}

static void test_dgehd2_basic_v2(void) {
    TEST_SUITE("dgehd2_ basic v2");

    TEST_CASE("offset non-unit leading dimension matches explicit transform and preserves guard rows");
    {
        const double top_base = 90.0;
        const double bottom_base = 190.0;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 5;
        double storage[15];
        double original[9] = {4.0, 3.0, 1.0, 2.0, 5.0, 6.0, 7.0, 8.0, 9.0};
        double expected[9];
        double tau[2] = {0.0, 0.0};
        double work[3] = {0.0, 0.0, 0.0};
        int info = -1;
        double *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "dgehd2_ offset non-unit leading dimension info");
        ASSERT_TRUE(fabs(tau[0]) > 0.0, "dgehd2_ offset non-unit leading dimension generates reflector");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);

        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_DBL(a[row + col * lda], expected[row + col * n], 1.0e-12,
                                  "dgehd2_ offset non-unit leading dimension matches explicit transform");
                }
            }
        }
    }

    TEST_CASE("offset non-unit leading dimension with narrow active subset leaves matrix unchanged");
    {
        const double top_base = 290.0;
        const double bottom_base = 390.0;
        int n = 4;
        int ilo = 2;
        int ihi = 3;
        int lda = 6;
        double storage[24];
        double original[16] = {4.0, 1.0, -2.0, 3.0, 5.0, 6.0, 7.0, 8.0, 9.0, -1.0, 2.0, 4.0, -3.0, 5.0, 6.0, 7.0};
        double tau[3] = {-1.0, -2.0, -3.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int info = -1;
        double *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "dgehd2_ narrow active subset info");
        ASSERT_EQ_DBL(tau[0], -1.0, 1.0e-15, "dgehd2_ narrow active subset leaves tau[0] unchanged");
        ASSERT_EQ_DBL(tau[1], -2.0, 1.0e-15, "dgehd2_ narrow active subset leaves tau[1] unchanged");
        ASSERT_EQ_DBL(tau[2], -3.0, 1.0e-15, "dgehd2_ narrow active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension quick return on unit-order matrix leaves sentinels unchanged");
    {
        const double top_base = 410.0;
        const double bottom_base = 510.0;
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int lda = 4;
        double storage[4];
        double original[1] = {6.0};
        double tau[1] = {-7.0};
        double work[1] = {-8.0};
        int info = -1;
        double *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "dgehd2_ unit-order quick return info");
        ASSERT_EQ_DBL(tau[0], -7.0, 1.0e-15, "dgehd2_ unit-order quick return leaves tau unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension with trailing active subset leaves matrix unchanged");
    {
        const double top_base = 610.0;
        const double bottom_base = 710.0;
        int n = 4;
        int ilo = 3;
        int ihi = 4;
        int lda = 6;
        double storage[24];
        double original[16] = {3.0, -1.0, 2.0, 4.0, 5.0, 7.0, 1.0, -2.0, 6.0, 8.0, 0.5, 9.0, -3.0, 2.5, 10.0, 11.0};
        double tau[3] = {1.5, 2.5, 3.5};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int info = -1;
        double *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "dgehd2_ trailing active subset info");
        ASSERT_EQ_DBL(tau[0], 1.5, 1.0e-15, "dgehd2_ trailing active subset leaves tau[0] unchanged");
        ASSERT_EQ_DBL(tau[1], 2.5, 1.0e-15, "dgehd2_ trailing active subset leaves tau[1] unchanged");
        ASSERT_EQ_DBL(tau[2], 3.5, 1.0e-15, "dgehd2_ trailing active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }

    TEST_CASE("offset non-unit leading dimension rejects invalid active subset");
    {
        const double top_base = 490.0;
        const double bottom_base = 590.0;
        int n = 4;
        int ilo = 3;
        int ihi = 2;
        int lda = 6;
        double storage[24];
        double original[16] = {2.0, 0.5, -1.0, 4.0, 5.0, 1.5, 6.0, -2.0, 7.0, 3.0, 8.0, 0.0, 9.0, -4.0, 10.0, 2.5};
        double tau[3] = {7.0, 8.0, 9.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};
        int info = 0;
        double *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        dgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, -3, "dgehd2_ invalid active subset reports ihi error");
        ASSERT_EQ_DBL(tau[0], 7.0, 1.0e-15, "dgehd2_ invalid active subset leaves tau[0] unchanged");
        ASSERT_EQ_DBL(tau[1], 8.0, 1.0e-15, "dgehd2_ invalid active subset leaves tau[1] unchanged");
        ASSERT_EQ_DBL(tau[2], 9.0, 1.0e-15, "dgehd2_ invalid active subset leaves tau[2] unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }
}

int main(void) {
    test_dgehd2_basic_v2();
    print_test_summary("dgehd2_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}