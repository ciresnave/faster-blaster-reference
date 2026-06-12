/* Additional edge-case coverage for cgebal_ */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static float _Complex make_complexf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void assert_complex_equal_f(float _Complex actual, float _Complex expected, float tolerance, const char *label) {
    char real_message[128];
    char imag_message[128];

    snprintf(real_message, sizeof(real_message), "%s real", label);
    snprintf(imag_message, sizeof(imag_message), "%s imag", label);
    ASSERT_EQ_FLT(crealf(expected), crealf(actual), tolerance, real_message);
    ASSERT_EQ_FLT(cimagf(expected), cimagf(actual), tolerance, imag_message);
}

static void assert_complex_array_unchanged_f(const float _Complex *actual, const float _Complex *expected, int count, const char *label) {
    for (int index = 0; index < count; index++) {
        char message[128];
        snprintf(message, sizeof(message), "%s[%d]", label, index);
        assert_complex_equal_f(actual[index], expected[index], 0.0F, message);
    }
}

static void assert_guard_rows_unchanged_c(const float _Complex *actual, const float _Complex *expected, int lda, int n, const char *label) {
    for (int col = 0; col < n; col++) {
        for (int row = n; row < lda; row++) {
            char message[128];
            snprintf(message, sizeof(message), "%s guard (%d,%d)", label, row, col);
            assert_complex_equal_f(actual[row + (col * lda)], expected[row + (col * lda)], 0.0F, message);
        }
    }
}

static void test_cgebal_basic_v2(void) {
    TEST_SUITE("cgebal_ basic v2");

    TEST_CASE("offset non-unit leading dimension with job=N preserves guard rows");
    {
        char job = 'N';
        int n = 3;
        int lda = 5;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        float _Complex a[15] = {
            make_complexf(1.0F, 0.5F), make_complexf(4.0F, -0.5F), make_complexf(7.0F, 1.5F), make_complexf(71.0F, 0.25F),
            make_complexf(72.0F, -0.25F), make_complexf(2.0F, -1.0F), make_complexf(5.0F, 0.75F), make_complexf(8.0F, -1.5F),
            make_complexf(73.0F, 0.5F), make_complexf(74.0F, -0.5F), make_complexf(3.0F, 1.25F), make_complexf(6.0F, -1.25F),
            make_complexf(9.0F, 0.125F), make_complexf(75.0F, 0.75F), make_complexf(76.0F, -0.75F),
        };
        float _Complex expected[15];
        float scale[3] = {-1.0F, -1.0F, -1.0F};

        memcpy(expected, a, sizeof(a));
        cgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "cgebal_ offset non-unit leading dimension job=N info");
        ASSERT_EQ_INT(1, ilo, "cgebal_ offset non-unit leading dimension job=N ilo");
        ASSERT_EQ_INT(3, ihi, "cgebal_ offset non-unit leading dimension job=N ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-6F, "cgebal_ offset non-unit leading dimension job=N scale0");
        ASSERT_EQ_FLT(1.0F, scale[1], 1.0e-6F, "cgebal_ offset non-unit leading dimension job=N scale1");
        ASSERT_EQ_FLT(1.0F, scale[2], 1.0e-6F, "cgebal_ offset non-unit leading dimension job=N scale2");
        assert_complex_array_unchanged_f(a, expected, 15, "cgebal_ offset non-unit leading dimension job=N matrix");
    }

    TEST_CASE("offset non-unit leading dimension with job=S rescales active block");
    {
        char job = 'S';
        int n = 2;
        int lda = 4;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        float _Complex a[8] = {
            make_complexf(1.0F, 0.0F), make_complexf(0.0F, 0.001F), make_complexf(81.0F, 0.25F), make_complexf(82.0F, -0.25F),
            make_complexf(0.0F, 1000.0F), make_complexf(1.0F, 0.0F), make_complexf(83.0F, 0.5F), make_complexf(84.0F, -0.5F),
        };
        float _Complex expected[8];
        float scale[2] = {0.0F, 0.0F};

        memcpy(expected, a, sizeof(a));
        cgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "cgebal_ offset non-unit leading dimension job=S info");
        ASSERT_EQ_INT(1, ilo, "cgebal_ offset non-unit leading dimension job=S ilo");
        ASSERT_EQ_INT(2, ihi, "cgebal_ offset non-unit leading dimension job=S ihi");
        ASSERT_TRUE((fabsf(scale[0] - 1.0F) > 1.0e-6F) || (fabsf(scale[1] - 1.0F) > 1.0e-6F),
                    "cgebal_ offset non-unit leading dimension job=S nontrivial scaling");
        ASSERT_TRUE(isfinite(crealf(a[0])) && isfinite(cimagf(a[0])) && isfinite(crealf(a[4])) && isfinite(cimagf(a[4])),
                    "cgebal_ offset non-unit leading dimension job=S finite active block");
        assert_guard_rows_unchanged_c(a, expected, lda, n, "cgebal_ offset non-unit leading dimension job=S");
    }

    TEST_CASE("lowercase job=b with offset non-unit leading dimension keeps diagonal matrix unchanged");
    {
        char job = 'b';
        int n = 2;
        int lda = 4;
        int ilo = -1;
        int ihi = -1;
        int info = -1;
        float _Complex a[8] = {
            make_complexf(42.0F, 7.0F), make_complexf(0.0F, 0.0F), make_complexf(91.0F, 0.25F), make_complexf(92.0F, -0.25F),
            make_complexf(0.0F, 0.0F), make_complexf(21.0F, -3.0F), make_complexf(93.0F, 0.5F), make_complexf(94.0F, -0.5F),
        };
        float _Complex expected[8];
        float scale[2] = {0.0F, 0.0F};

        memcpy(expected, a, sizeof(a));
        cgebal_(&job, &n, a, &lda, &ilo, &ihi, scale, &info);

        ASSERT_EQ_INT(0, info, "cgebal_ lowercase offset non-unit leading dimension info");
        ASSERT_EQ_INT(1, ilo, "cgebal_ lowercase offset non-unit leading dimension ilo");
        ASSERT_EQ_INT(2, ihi, "cgebal_ lowercase offset non-unit leading dimension ihi");
        ASSERT_EQ_FLT(1.0F, scale[0], 1.0e-6F, "cgebal_ lowercase offset non-unit leading dimension scale0");
        ASSERT_EQ_FLT(1.0F, scale[1], 1.0e-6F, "cgebal_ lowercase offset non-unit leading dimension scale1");
        assert_complex_array_unchanged_f(a, expected, 8, "cgebal_ lowercase offset non-unit leading dimension matrix");
    }
}

int main(void) {
    srand(42);
    test_cgebal_basic_v2();
    print_test_summary("cgebal_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
