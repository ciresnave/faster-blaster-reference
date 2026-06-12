/* Additional edge-case coverage for cgebd2_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define REALPARTF(c) (((float *)&(c))[0])
#define IMAGPARTF(c) (((float *)&(c))[1])

static float _Complex make_complexf(float real, float imag) {
    float _Complex value = 0.0F;
    REALPARTF(value) = real;
    IMAGPARTF(value) = imag;
    return value;
}

static void assert_complexf_equal(float _Complex actual, float _Complex expected, float tol, const char *label) {
    char real_label[128];
    char imag_label[128];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(REALPARTF(actual), REALPARTF(expected), tol, real_label);
    ASSERT_EQ_FLT(IMAGPARTF(actual), IMAGPARTF(expected), tol, imag_label);
}

static void assert_guard_rows_unchanged_c(const float _Complex *actual, const float _Complex *expected, int lda,
                                          int active_rows, int cols, const char *prefix) {
    for (int col = 0; col < cols; ++col) {
        for (int row = active_rows; row < lda; ++row) {
            char label[128];
            snprintf(label, sizeof(label), "%s guard row %d col %d", prefix, row, col);
            assert_complexf_equal(actual[row + (col * lda)], expected[row + (col * lda)], 0.0F, label);
        }
    }
}

static void assert_complex_array_unchanged(const float _Complex *actual, const float _Complex *expected, int count,
                                           const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d] unchanged", prefix, i);
        assert_complexf_equal(actual[i], expected[i], 0.0F, label);
    }
}

static void assert_float_array_unchanged(const float *actual, const float *expected, int count, const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d] unchanged", prefix, i);
        ASSERT_EQ_FLT(actual[i], expected[i], 0.0F, label);
    }
}

static void test_cgebd2_basic_v2(void) {
    TEST_SUITE("cgebd2_ basic v2");

    TEST_CASE("wide bidiagonal with leading-dimension guard rows stays bidiagonal");
    {
        int m = 2;
        int n = 3;
        int lda = 4;
        float _Complex a[12] = {
            make_complexf(4.0F, 0.0F), make_complexf(0.0F, 0.0F), make_complexf(81.0F, 1.0F), make_complexf(82.0F, -1.0F),
            make_complexf(1.0F, 0.0F), make_complexf(3.0F, 0.0F), make_complexf(83.0F, 1.5F), make_complexf(84.0F, -1.5F),
            make_complexf(0.0F, 0.0F), make_complexf(2.0F, 0.0F), make_complexf(85.0F, 2.0F), make_complexf(86.0F, -2.0F)
        };
        float _Complex expected[12];
        float d[2] = {-1.0F, -1.0F};
        float e[2] = {-2.0F, -2.0F};
        float _Complex tauq[2] = {make_complexf(9.0F, 1.0F), make_complexf(9.0F, -1.0F)};
        float _Complex taup[2] = {make_complexf(8.0F, 1.0F), make_complexf(8.0F, -1.0F)};
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "cgebd2_ wide bidiagonal info");
        ASSERT_EQ_FLT(d[0], 4.0F, 1.0e-5F, "cgebd2_ wide bidiagonal d0");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0e-5F, "cgebd2_ wide bidiagonal d1");
        ASSERT_EQ_FLT(e[0], 1.0F, 1.0e-5F, "cgebd2_ wide bidiagonal e0");
        ASSERT_EQ_FLT(e[1], 2.0F, 1.0e-5F, "cgebd2_ wide bidiagonal e1");
        ASSERT_EQ_FLT(REALPARTF(tauq[0]), 0.0F, 1.0e-5F, "cgebd2_ wide bidiagonal tauq0 real");
        ASSERT_EQ_FLT(IMAGPARTF(tauq[0]), 0.0F, 1.0e-5F, "cgebd2_ wide bidiagonal tauq0 imag");
        ASSERT_EQ_FLT(REALPARTF(tauq[1]), 0.0F, 1.0e-5F, "cgebd2_ wide bidiagonal tauq1 real");
        ASSERT_EQ_FLT(IMAGPARTF(tauq[1]), 0.0F, 1.0e-5F, "cgebd2_ wide bidiagonal tauq1 imag");
        ASSERT_EQ_FLT(REALPARTF(taup[0]), 0.0F, 1.0e-5F, "cgebd2_ wide bidiagonal taup0 real");
        ASSERT_EQ_FLT(IMAGPARTF(taup[0]), 0.0F, 1.0e-5F, "cgebd2_ wide bidiagonal taup0 imag");
        ASSERT_EQ_FLT(REALPARTF(taup[1]), 0.0F, 1.0e-5F, "cgebd2_ wide bidiagonal taup1 real");
        ASSERT_EQ_FLT(IMAGPARTF(taup[1]), 0.0F, 1.0e-5F, "cgebd2_ wide bidiagonal taup1 imag");
        assert_guard_rows_unchanged_c(a, expected, lda, m, n, "cgebd2_ wide bidiagonal");
    }

    TEST_CASE("tall matrix with offset non-unit leading dimension preserves guard rows");
    {
        int m = 3;
        int n = 2;
        int lda = 5;
        float _Complex a[10] = {
            make_complexf(1.0F, 0.5F), make_complexf(3.0F, -1.0F), make_complexf(5.0F, 2.0F), make_complexf(71.0F, 1.0F),
            make_complexf(72.0F, -1.0F), make_complexf(2.0F, -0.25F), make_complexf(4.0F, 1.5F), make_complexf(6.0F, -2.0F),
            make_complexf(73.0F, 1.25F), make_complexf(74.0F, -1.25F)
        };
        float _Complex expected[10];
        float d[2] = {0.0F, 0.0F};
        float e[1] = {0.0F};
        float _Complex tauq[2] = {0.0F, 0.0F};
        float _Complex taup[2] = {0.0F, 0.0F};
        float _Complex work[2] = {0.0F, 0.0F};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "cgebd2_ offset non-unit leading dimension info");
        ASSERT_TRUE(fabsf(d[0]) > 1.0e-6F, "cgebd2_ offset non-unit leading dimension d0 nonzero");
        ASSERT_TRUE(fabsf(d[1]) > 1.0e-6F, "cgebd2_ offset non-unit leading dimension d1 nonzero");
        ASSERT_TRUE(fabsf(e[0]) > 1.0e-6F, "cgebd2_ offset non-unit leading dimension e0 nonzero");
        ASSERT_TRUE((fabsf(REALPARTF(tauq[0])) + fabsf(IMAGPARTF(tauq[0]))) > 1.0e-5F,
                    "cgebd2_ offset non-unit leading dimension tauq0 nonzero");
        assert_guard_rows_unchanged_c(a, expected, lda, m, n, "cgebd2_ offset non-unit leading dimension");
    }

    TEST_CASE("m=0 quick return leaves outputs unchanged");
    {
        int m = 0;
        int n = 3;
        int lda = 1;
        float _Complex a[3] = {make_complexf(7.0F, 1.0F), make_complexf(8.0F, -1.0F), make_complexf(9.0F, 0.5F)};
        float _Complex expected_a[3];
        float d[1] = {11.0F};
        float expected_d[1];
        float e[1] = {12.0F};
        float expected_e[1];
        float _Complex tauq[1] = {make_complexf(13.0F, 1.0F)};
        float _Complex expected_tauq[1];
        float _Complex taup[1] = {make_complexf(14.0F, -1.0F)};
        float _Complex expected_taup[1];
        float _Complex work[1] = {make_complexf(15.0F, 0.25F)};
        float _Complex expected_work[1];
        int info = -1;

        memcpy(expected_a, a, sizeof(a));
        memcpy(expected_d, d, sizeof(d));
        memcpy(expected_e, e, sizeof(e));
        memcpy(expected_tauq, tauq, sizeof(tauq));
        memcpy(expected_taup, taup, sizeof(taup));
        memcpy(expected_work, work, sizeof(work));
        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "cgebd2_ m=0 info");
        assert_complex_array_unchanged(a, expected_a, 3, "cgebd2_ m=0 a");
        assert_float_array_unchanged(d, expected_d, 1, "cgebd2_ m=0 d");
        assert_float_array_unchanged(e, expected_e, 1, "cgebd2_ m=0 e");
        assert_complex_array_unchanged(tauq, expected_tauq, 1, "cgebd2_ m=0 tauq");
        assert_complex_array_unchanged(taup, expected_taup, 1, "cgebd2_ m=0 taup");
        assert_complex_array_unchanged(work, expected_work, 1, "cgebd2_ m=0 work");
    }

    TEST_CASE("single-column reduction keeps e unchanged and clears taup");
    {
        int m = 3;
        int n = 1;
        int lda = 4;
        float _Complex a[4] = {make_complexf(2.0F, 1.0F), make_complexf(-1.0F, 0.5F), make_complexf(3.0F, -2.0F),
                               make_complexf(77.0F, 1.25F)};
        float _Complex expected[4];
        float d[1] = {0.0F};
        float e[1] = {33.0F};
        float _Complex tauq[1] = {0.0F};
        float _Complex taup[1] = {make_complexf(44.0F, -1.0F)};
        float _Complex work[1] = {0.0F};
        int info = -1;

        memcpy(expected, a, sizeof(a));
        cgebd2_(&m, &n, a, &lda, d, e, tauq, taup, work, &info);

        ASSERT_EQ_INT(info, 0, "cgebd2_ single column info");
        ASSERT_TRUE(fabsf(d[0]) > 1.0e-5F, "cgebd2_ single column d0 nonzero");
        ASSERT_TRUE((fabsf(REALPARTF(tauq[0])) + fabsf(IMAGPARTF(tauq[0]))) > 1.0e-5F,
                    "cgebd2_ single column tauq0 nonzero");
        ASSERT_EQ_FLT(e[0], 33.0F, 0.0F, "cgebd2_ single column e unchanged");
        ASSERT_EQ_FLT(REALPARTF(taup[0]), 0.0F, 1.0e-5F, "cgebd2_ single column taup0 real");
        ASSERT_EQ_FLT(IMAGPARTF(taup[0]), 0.0F, 1.0e-5F, "cgebd2_ single column taup0 imag");
        assert_guard_rows_unchanged_c(a, expected, lda, m, n, "cgebd2_ single column");
    }
}

int main(void) {
    srand(42);
    test_cgebd2_basic_v2();
    print_test_summary("cgebd2_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef REALPARTF
#undef IMAGPARTF

