/* Additional deterministic tests for dlanst_. */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double dlanst_(char *norm, int *n, double *d, double *e);

static void test_dlanst_active_subset_nonunit_padded_layout(void) {
    TEST_SUITE("dlanst_ v2");

    TEST_CASE("Active subset in a non-unit padded layout computes the one norm from the symmetric tridiagonal entries");
    {
        char norm = '1';
        int n = 3;
        double d_storage[5] = {91.0, 1.0, 5.0, 2.0, 92.0};
        double e_storage[4] = {81.0, 3.0, 4.0, 82.0};
        double *d = d_storage + 1;
        double *e = e_storage + 1;

        double value = dlanst_(&norm, &n, d, e);

        ASSERT_EQ_DBL(value, 12.0, 1.0e-12,
                      "dlanst_ computes the active subset one norm in a non-unit padded layout");
        ASSERT_EQ_DBL(d_storage[0], 91.0, 1.0e-12,
                      "dlanst_ preserves the leading diagonal sentinel");
        ASSERT_EQ_DBL(e_storage[0], 81.0, 1.0e-12,
                      "dlanst_ preserves the leading off-diagonal sentinel");
        ASSERT_EQ_DBL(d_storage[4], 92.0, 1.0e-12,
                      "dlanst_ preserves the trailing diagonal sentinel");
        ASSERT_EQ_DBL(e_storage[3], 82.0, 1.0e-12,
                      "dlanst_ preserves the trailing off-diagonal sentinel");
    }
}

static void test_dlanst_frobenius_active_subset_nonunit_padded_layout(void) {
    TEST_CASE("Active subset in a non-unit padded layout computes the Frobenius norm from the symmetric tridiagonal entries");
    {
        char norm = 'F';
        int n = 3;
        double d_storage[5] = {101.0, 1.0, 5.0, 2.0, 102.0};
        double e_storage[4] = {111.0, 3.0, 4.0, 112.0};
        double *d = d_storage + 1;
        double *e = e_storage + 1;

        double value = dlanst_(&norm, &n, d, e);

        ASSERT_EQ_DBL(value, sqrt(80.0), 1.0e-12,
                      "dlanst_ computes the active subset Frobenius norm in a non-unit padded layout");
        ASSERT_EQ_DBL(d_storage[0], 101.0, 1.0e-12,
                      "dlanst_ preserves Frobenius leading diagonal padding");
        ASSERT_EQ_DBL(e_storage[3], 112.0, 1.0e-12,
                      "dlanst_ preserves Frobenius trailing off-diagonal padding");
    }
}

static void test_dlanst_detects_invalid_norm_nonunit_padded_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit padded layout by returning zero");
    {
        char norm = 'Q';
        int n = 3;
        double d_storage[5] = {121.0, 1.0, 5.0, 2.0, 122.0};
        double e_storage[4] = {131.0, 3.0, 4.0, 132.0};
        double *d = d_storage + 1;
        double *e = e_storage + 1;

        double value = dlanst_(&norm, &n, d, e);

        ASSERT_EQ_DBL(value, 0.0, 1.0e-12,
                      "dlanst_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(d_storage[0], 121.0, 1.0e-12,
                      "dlanst_ preserves invalid-norm leading diagonal padding");
        ASSERT_EQ_DBL(e_storage[3], 132.0, 1.0e-12,
                      "dlanst_ preserves invalid-norm trailing off-diagonal padding");
    }
}

static void test_dlanst_boundary_singleton_nonunit_padded_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit padded layout honors a lowercase selector and ignores extra off-diagonal padding");
    {
        char norm = 'o';
        int n = 1;
        double d_storage[3] = {141.0, -6.0, 142.0};
        double e_storage[3] = {151.0, 7.0, 152.0};
        double *d = d_storage + 1;
        double *e = e_storage + 1;

        double value = dlanst_(&norm, &n, d, e);

        ASSERT_EQ_DBL(value, 6.0, 1.0e-12,
                      "dlanst_ uses only the singleton diagonal entry");
        ASSERT_EQ_DBL(e[0], 7.0, 1.0e-12,
                      "dlanst_ leaves extra singleton off-diagonal padding unchanged");
        ASSERT_EQ_DBL(d_storage[2], 142.0, 1.0e-12,
                      "dlanst_ preserves trailing singleton diagonal padding");
    }
}

static void test_dlanst_max_norm_active_subset_nonunit_padded_layout(void) {
    TEST_CASE("Active subset in a non-unit padded layout computes the max norm from the symmetric tridiagonal entries");
    {
        char norm = 'm';
        int n = 3;
        double d_storage[5] = {161.0, 1.0, 5.0, 2.0, 162.0};
        double e_storage[4] = {171.0, -7.0, 4.0, 172.0};
        double *d = d_storage + 1;
        double *e = e_storage + 1;

        double value = dlanst_(&norm, &n, d, e);

        ASSERT_EQ_DBL(value, 7.0, 1.0e-12,
                      "dlanst_ picks the largest active off-diagonal magnitude in the non-unit padded layout");
        ASSERT_EQ_DBL(d_storage[0], 161.0, 1.0e-12,
                      "dlanst_ preserves max-norm leading diagonal padding");
        ASSERT_EQ_DBL(e_storage[3], 172.0, 1.0e-12,
                      "dlanst_ preserves max-norm trailing off-diagonal padding");
    }
}

int main(void) {
    test_dlanst_active_subset_nonunit_padded_layout();
    test_dlanst_frobenius_active_subset_nonunit_padded_layout();
    test_dlanst_detects_invalid_norm_nonunit_padded_layout();
    test_dlanst_boundary_singleton_nonunit_padded_layout();
    test_dlanst_max_norm_active_subset_nonunit_padded_layout();
    print_test_summary("dlanst_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}