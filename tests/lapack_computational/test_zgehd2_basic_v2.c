/* Test for zgehd2_ v2 */
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>

static double _Complex make_complexd(double real_part, double imag_part) {
    return real_part + imag_part * _Complex_I;
}

static void build_explicit_result(const double _Complex *input, double _Complex tau, double _Complex v2,
                                  double _Complex *result) {
    const int n = 3;
    double _Complex q[9] = {1.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                            0.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                            0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I};
    double _Complex tmp[9];
    double _Complex v[2] = {1.0 + 0.0 * _Complex_I, v2};

    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + ((col + 1) * n)] -= tau * v[row] * conj(v[col]);
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            double _Complex sum = 0.0 + 0.0 * _Complex_I;
            for (int inner = 0; inner < n; ++inner) {
                sum += q[row + (inner * n)] * input[inner + (col * n)];
            }
            tmp[row + (col * n)] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            double _Complex sum = 0.0 + 0.0 * _Complex_I;
            for (int inner = 0; inner < n; ++inner) {
                sum += tmp[row + (inner * n)] * conj(q[col + (inner * n)]);
            }
            result[row + (col * n)] = sum;
        }
    }
}

static void initialize_storage(double _Complex *storage, int lda, int n, double top_base, double bottom_base) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            storage[row + (col * lda)] = make_complexd(-500.0 - (double)(10 * col + row), 50.0 + (double)row);
        }
        storage[col * lda] = make_complexd(top_base + (double)col, 0.25 * (double)(col + 1));
        storage[(lda - 1) + (col * lda)] = make_complexd(bottom_base + (double)col, -0.5 * (double)(col + 1));
    }
}

static void load_active_matrix(double _Complex *storage, int lda, int n, const double _Complex *values) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            storage[1 + row + (col * lda)] = values[row + (col * n)];
        }
    }
}

static void assert_guard_rows_unchanged(const double _Complex *storage, int lda, int n, double top_base,
                                        double bottom_base) {
    for (int col = 0; col < n; ++col) {
        ASSERT_EQ_DBL(creal(storage[col * lda]), top_base + (double)col, 1.0e-15,
                      "zgehd2_ top guard row real unchanged");
        ASSERT_EQ_DBL(cimag(storage[col * lda]), 0.25 * (double)(col + 1), 1.0e-15,
                      "zgehd2_ top guard row imag unchanged");
        ASSERT_EQ_DBL(creal(storage[(lda - 1) + (col * lda)]), bottom_base + (double)col, 1.0e-15,
                      "zgehd2_ bottom guard row real unchanged");
        ASSERT_EQ_DBL(cimag(storage[(lda - 1) + (col * lda)]), -0.5 * (double)(col + 1), 1.0e-15,
                      "zgehd2_ bottom guard row imag unchanged");
    }
}

static void assert_active_matrix_unchanged(const double _Complex *a, int lda, int n, const double _Complex *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            ASSERT_EQ_DBL(creal(a[row + (col * lda)]), creal(expected[row + (col * n)]), 1.0e-15,
                          "zgehd2_ active matrix real unchanged");
            ASSERT_EQ_DBL(cimag(a[row + (col * lda)]), cimag(expected[row + (col * n)]), 1.0e-15,
                          "zgehd2_ active matrix imag unchanged");
        }
    }
}

static void test_zgehd2_basic_v2(void) {
    TEST_SUITE("zgehd2_ basic v2");

    TEST_CASE("offset non-unit leading dimension matches explicit transform and preserves guard rows");
    {
        const double top_base = 90.0;
        const double bottom_base = 190.0;
        int n = 3;
        int ilo = 1;
        int ihi = 3;
        int lda = 5;
        double _Complex storage[15];
        double _Complex original[9] = {make_complexd(4.0, 0.0),  make_complexd(3.0, -1.0), make_complexd(1.0, 2.0),
                                       make_complexd(2.0, 1.0),  make_complexd(5.0, 0.0),  make_complexd(6.0, -1.0),
                                       make_complexd(7.0, -2.0), make_complexd(8.0, 1.0),  make_complexd(9.0, 0.0)};
        double _Complex expected[9];
        double _Complex tau[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex work[3] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        int info = -1;
        double _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);
        build_explicit_result(original, tau[0], a[2], expected);

        ASSERT_EQ_INT(info, 0, "zgehd2_ offset non-unit leading dimension info");
        ASSERT_TRUE(cabs(tau[0]) > 0.0, "zgehd2_ offset non-unit leading dimension generates reflector");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);

        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < n; ++row) {
                if (row <= col + 1) {
                    ASSERT_EQ_DBL(creal(a[row + (col * lda)]), creal(expected[row + (col * n)]), 1.0e-12,
                                  "zgehd2_ offset non-unit leading dimension real matches explicit transform");
                    ASSERT_EQ_DBL(cimag(a[row + (col * lda)]), cimag(expected[row + (col * n)]), 1.0e-12,
                                  "zgehd2_ offset non-unit leading dimension imag matches explicit transform");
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
        double _Complex storage[24];
        double _Complex original[16] = {
            make_complexd(4.0, 0.0),  make_complexd(1.0, -1.0),  make_complexd(-2.0, 0.5), make_complexd(3.0, 2.0),
            make_complexd(5.0, 1.5),  make_complexd(6.0, 0.0),   make_complexd(7.0, -0.5), make_complexd(8.0, 1.0),
            make_complexd(9.0, -2.0), make_complexd(-1.0, 0.75), make_complexd(2.0, 1.25), make_complexd(4.0, -1.5),
            make_complexd(-3.0, 0.0), make_complexd(5.0, -0.25), make_complexd(6.0, 0.5),  make_complexd(7.0, 1.5)};
        double _Complex tau[3] = {make_complexd(-1.0, 0.5), make_complexd(-2.0, 1.0), make_complexd(-3.0, 1.5)};
        double _Complex work[4] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                                   0.0 + 0.0 * _Complex_I};
        int info = -1;
        double _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "zgehd2_ narrow active subset info");
        ASSERT_EQ_DBL(creal(tau[0]), -1.0, 1.0e-15, "zgehd2_ narrow active subset leaves tau[0] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.5, 1.0e-15, "zgehd2_ narrow active subset leaves tau[0] imag unchanged");
        ASSERT_EQ_DBL(creal(tau[1]), -2.0, 1.0e-15, "zgehd2_ narrow active subset leaves tau[1] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[1]), 1.0, 1.0e-15, "zgehd2_ narrow active subset leaves tau[1] imag unchanged");
        ASSERT_EQ_DBL(creal(tau[2]), -3.0, 1.0e-15, "zgehd2_ narrow active subset leaves tau[2] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[2]), 1.5, 1.0e-15, "zgehd2_ narrow active subset leaves tau[2] imag unchanged");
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
        double _Complex storage[4];
        double _Complex original[1] = {make_complexd(6.0, -1.0)};
        double _Complex tau[1] = {make_complexd(-7.0, 0.5)};
        double _Complex work[1] = {make_complexd(-8.0, 1.0)};
        int info = -1;
        double _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "zgehd2_ unit-order quick return info");
        ASSERT_EQ_DBL(creal(tau[0]), -7.0, 1.0e-15, "zgehd2_ unit-order quick return leaves tau real unchanged");
        ASSERT_EQ_DBL(cimag(tau[0]), 0.5, 1.0e-15, "zgehd2_ unit-order quick return leaves tau imag unchanged");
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
        double _Complex storage[24];
        double _Complex original[16] = {
            make_complexd(3.0, 0.5),  make_complexd(-1.0, 1.0), make_complexd(2.0, -0.5), make_complexd(4.0, 0.25),
            make_complexd(5.0, -1.0), make_complexd(7.0, 0.0),  make_complexd(1.0, 0.75), make_complexd(-2.0, -0.25),
            make_complexd(6.0, 1.5),  make_complexd(8.0, -0.5), make_complexd(0.5, 0.5),  make_complexd(9.0, -1.25),
            make_complexd(-3.0, 0.0), make_complexd(2.5, 1.0),  make_complexd(10.0, 0.5), make_complexd(11.0, -1.5)};
        double _Complex tau[3] = {make_complexd(1.5, -0.25), make_complexd(2.5, -0.5), make_complexd(3.5, -0.75)};
        double _Complex work[4] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                                   0.0 + 0.0 * _Complex_I};
        int info = -1;
        double _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, 0, "zgehd2_ trailing active subset info");
        ASSERT_EQ_DBL(creal(tau[0]), 1.5, 1.0e-15, "zgehd2_ trailing active subset leaves tau[0] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[0]), -0.25, 1.0e-15, "zgehd2_ trailing active subset leaves tau[0] imag unchanged");
        ASSERT_EQ_DBL(creal(tau[1]), 2.5, 1.0e-15, "zgehd2_ trailing active subset leaves tau[1] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[1]), -0.5, 1.0e-15, "zgehd2_ trailing active subset leaves tau[1] imag unchanged");
        ASSERT_EQ_DBL(creal(tau[2]), 3.5, 1.0e-15, "zgehd2_ trailing active subset leaves tau[2] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[2]), -0.75, 1.0e-15, "zgehd2_ trailing active subset leaves tau[2] imag unchanged");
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
        double _Complex storage[24];
        double _Complex original[16] = {
            make_complexd(2.0, -0.5),  make_complexd(0.5, 1.0),   make_complexd(-1.0, 0.25), make_complexd(4.0, -1.0),
            make_complexd(5.0, 0.5),   make_complexd(1.5, -1.5),  make_complexd(6.0, 2.0),   make_complexd(-2.0, 0.0),
            make_complexd(7.0, -0.75), make_complexd(3.0, 1.25),  make_complexd(8.0, 0.5),   make_complexd(0.0, 2.0),
            make_complexd(9.0, -1.5),  make_complexd(-4.0, 0.75), make_complexd(10.0, 0.0),  make_complexd(2.5, -0.5)};
        double _Complex tau[3] = {make_complexd(7.0, -1.0), make_complexd(8.0, -0.5), make_complexd(9.0, 0.25)};
        double _Complex work[4] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                                   0.0 + 0.0 * _Complex_I};
        int info = 0;
        double _Complex *a = &storage[1];

        initialize_storage(storage, lda, n, top_base, bottom_base);
        load_active_matrix(storage, lda, n, original);

        zgehd2_(&n, &ilo, &ihi, a, &lda, tau, work, &info);

        ASSERT_EQ_INT(info, -3, "zgehd2_ invalid active subset reports ihi error");
        ASSERT_EQ_DBL(creal(tau[0]), 7.0, 1.0e-15, "zgehd2_ invalid active subset leaves tau[0] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[0]), -1.0, 1.0e-15, "zgehd2_ invalid active subset leaves tau[0] imag unchanged");
        ASSERT_EQ_DBL(creal(tau[1]), 8.0, 1.0e-15, "zgehd2_ invalid active subset leaves tau[1] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[1]), -0.5, 1.0e-15, "zgehd2_ invalid active subset leaves tau[1] imag unchanged");
        ASSERT_EQ_DBL(creal(tau[2]), 9.0, 1.0e-15, "zgehd2_ invalid active subset leaves tau[2] real unchanged");
        ASSERT_EQ_DBL(cimag(tau[2]), 0.25, 1.0e-15, "zgehd2_ invalid active subset leaves tau[2] imag unchanged");
        assert_guard_rows_unchanged(storage, lda, n, top_base, bottom_base);
        assert_active_matrix_unchanged(a, lda, n, original);
    }
}

int main(void) {
    test_zgehd2_basic_v2();
    print_test_summary("zgehd2_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}