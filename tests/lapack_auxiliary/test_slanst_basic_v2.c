/* Additional deterministic tests for slanst_. */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float slanst_(char *norm, int *n, float *d, float *e);

static void test_slanst_active_subset_nonunit_padded_layout(void) {
    TEST_SUITE("slanst_ v2");

    TEST_CASE("Active subset in a non-unit padded layout computes the one norm from the symmetric tridiagonal entries");
    {
        char norm = '1';
        int n = 3;
        float d_storage[5] = {91.0F, 1.0F, 5.0F, 2.0F, 92.0F};
        float e_storage[4] = {81.0F, 3.0F, 4.0F, 82.0F};
        float *d = d_storage + 1;
        float *e = e_storage + 1;

        float value = slanst_(&norm, &n, d, e);

        ASSERT_EQ_FLT(value, 12.0F, 1.0e-5F,
                      "slanst_ computes the active subset one norm in a non-unit padded layout");
        ASSERT_EQ_FLT(d_storage[0], 91.0F, 1.0e-5F,
                      "slanst_ preserves the leading diagonal sentinel");
        ASSERT_EQ_FLT(e_storage[0], 81.0F, 1.0e-5F,
                      "slanst_ preserves the leading off-diagonal sentinel");
        ASSERT_EQ_FLT(d_storage[4], 92.0F, 1.0e-5F,
                      "slanst_ preserves the trailing diagonal sentinel");
        ASSERT_EQ_FLT(e_storage[3], 82.0F, 1.0e-5F,
                      "slanst_ preserves the trailing off-diagonal sentinel");
    }
}

static void test_slanst_frobenius_active_subset_nonunit_padded_layout(void) {
    TEST_CASE("Active subset in a non-unit padded layout computes the Frobenius norm from the symmetric tridiagonal entries");
    {
        char norm = 'F';
        int n = 3;
        float d_storage[5] = {101.0F, 1.0F, 5.0F, 2.0F, 102.0F};
        float e_storage[4] = {111.0F, 3.0F, 4.0F, 112.0F};
        float *d = d_storage + 1;
        float *e = e_storage + 1;

        float value = slanst_(&norm, &n, d, e);

        ASSERT_EQ_FLT(value, sqrtf(80.0F), 1.0e-5F,
                      "slanst_ computes the active subset Frobenius norm in a non-unit padded layout");
        ASSERT_EQ_FLT(d_storage[0], 101.0F, 1.0e-5F,
                      "slanst_ preserves Frobenius leading diagonal padding");
        ASSERT_EQ_FLT(e_storage[3], 112.0F, 1.0e-5F,
                      "slanst_ preserves Frobenius trailing off-diagonal padding");
    }
}

static void test_slanst_detects_invalid_norm_nonunit_padded_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit padded layout by returning zero");
    {
        char norm = 'Q';
        int n = 3;
        float d_storage[5] = {121.0F, 1.0F, 5.0F, 2.0F, 122.0F};
        float e_storage[4] = {131.0F, 3.0F, 4.0F, 132.0F};
        float *d = d_storage + 1;
        float *e = e_storage + 1;

        float value = slanst_(&norm, &n, d, e);

        ASSERT_EQ_FLT(value, 0.0F, 1.0e-5F,
                      "slanst_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(d_storage[0], 121.0F, 1.0e-5F,
                      "slanst_ preserves invalid-norm leading diagonal padding");
        ASSERT_EQ_FLT(e_storage[3], 132.0F, 1.0e-5F,
                      "slanst_ preserves invalid-norm trailing off-diagonal padding");
    }
}

static void test_slanst_boundary_singleton_nonunit_padded_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit padded layout honors a lowercase selector and ignores extra off-diagonal padding");
    {
        char norm = 'o';
        int n = 1;
        float d_storage[3] = {141.0F, -6.0F, 142.0F};
        float e_storage[3] = {151.0F, 7.0F, 152.0F};
        float *d = d_storage + 1;
        float *e = e_storage + 1;

        float value = slanst_(&norm, &n, d, e);

        ASSERT_EQ_FLT(value, 6.0F, 1.0e-5F,
                      "slanst_ uses only the singleton diagonal entry");
        ASSERT_EQ_FLT(e[0], 7.0F, 1.0e-5F,
                      "slanst_ leaves extra singleton off-diagonal padding unchanged");
        ASSERT_EQ_FLT(d_storage[2], 142.0F, 1.0e-5F,
                      "slanst_ preserves trailing singleton diagonal padding");
    }
}

static void test_slanst_max_norm_active_subset_nonunit_padded_layout(void) {
    TEST_CASE("Active subset in a non-unit padded layout computes the max norm from the symmetric tridiagonal entries");
    {
        char norm = 'm';
        int n = 3;
        float d_storage[5] = {161.0F, 1.0F, 5.0F, 2.0F, 162.0F};
        float e_storage[4] = {171.0F, -7.0F, 4.0F, 172.0F};
        float *d = d_storage + 1;
        float *e = e_storage + 1;

        float value = slanst_(&norm, &n, d, e);

        ASSERT_EQ_FLT(value, 7.0F, 1.0e-5F,
                      "slanst_ picks the largest active off-diagonal magnitude in the non-unit padded layout");
        ASSERT_EQ_FLT(d_storage[0], 161.0F, 1.0e-5F,
                      "slanst_ preserves max-norm leading diagonal padding");
        ASSERT_EQ_FLT(e_storage[3], 172.0F, 1.0e-5F,
                      "slanst_ preserves max-norm trailing off-diagonal padding");
    }
}

int main(void) {
    test_slanst_active_subset_nonunit_padded_layout();
    test_slanst_frobenius_active_subset_nonunit_padded_layout();
    test_slanst_detects_invalid_norm_nonunit_padded_layout();
    test_slanst_boundary_singleton_nonunit_padded_layout();
    test_slanst_max_norm_active_subset_nonunit_padded_layout();
    print_test_summary("slanst_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}