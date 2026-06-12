#ifndef SCALAPACK_PLARFG_FN
#error SCALAPACK_PLARFG_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFG_DIRECT_FN
#error SCALAPACK_PLARFG_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFG_LABEL
#error SCALAPACK_PLARFG_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFG_VALUE_TYPE
#error SCALAPACK_PLARFG_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFG_VALUE
#error SCALAPACK_PLARFG_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARFG_ASSERT_EQ
#error SCALAPACK_PLARFG_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void plarfg_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 13;
    }
}

static void plarfg_assert_array_eq(const SCALAPACK_PLARFG_VALUE_TYPE *actual,
                                   const SCALAPACK_PLARFG_VALUE_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLARFG_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_n_equals_one_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PLARFG_LABEL " basic");
    TEST_CASE(SCALAPACK_PLARFG_LABEL ": n equals one matches direct routine");

    int n = 1;
    int incx = 1;
    int iax = 7;
    int jax = 9;
    int ix = 11;
    int jx = 13;
    int descx[9];
    SCALAPACK_PLARFG_VALUE_TYPE direct_alpha = SCALAPACK_PLARFG_VALUE(2.0, 3.0);
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_alpha = SCALAPACK_PLARFG_VALUE(2.0, 3.0);
    SCALAPACK_PLARFG_VALUE_TYPE direct_x[1] = {SCALAPACK_PLARFG_VALUE(7.0, 1.0)};
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_x[1] = {SCALAPACK_PLARFG_VALUE(7.0, 1.0)};
    SCALAPACK_PLARFG_VALUE_TYPE direct_tau = SCALAPACK_PLARFG_VALUE(-1.0, 0.5);
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_tau = SCALAPACK_PLARFG_VALUE(-1.0, 0.5);

    plarfg_fill_desc(descx, 101);

    SCALAPACK_PLARFG_DIRECT_FN(&n, &direct_alpha, direct_x, &incx, &direct_tau);
    SCALAPACK_PLARFG_FN(&n, &wrapper_alpha, &iax, &jax, wrapper_x, &ix, &jx, descx, &incx, &wrapper_tau);

    SCALAPACK_PLARFG_ASSERT_EQ(wrapper_alpha, direct_alpha, SCALAPACK_PLARFG_LABEL " n1 alpha");
    plarfg_assert_array_eq(wrapper_x, direct_x, 1, SCALAPACK_PLARFG_LABEL " n1 x");
    SCALAPACK_PLARFG_ASSERT_EQ(wrapper_tau, direct_tau, SCALAPACK_PLARFG_LABEL " n1 tau");
}

static void test_basic_input_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARFG_LABEL ": basic input matches direct routine");

    int n = 2;
    int incx = 1;
    int iax = 3;
    int jax = 5;
    int ix = 7;
    int jx = 9;
    int descx[9];
    SCALAPACK_PLARFG_VALUE_TYPE direct_alpha = SCALAPACK_PLARFG_VALUE(1.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_alpha = SCALAPACK_PLARFG_VALUE(1.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE direct_x[1] = {SCALAPACK_PLARFG_VALUE(1.0, 0.0)};
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_x[1] = {SCALAPACK_PLARFG_VALUE(1.0, 0.0)};
    SCALAPACK_PLARFG_VALUE_TYPE direct_tau = SCALAPACK_PLARFG_VALUE(0.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_tau = SCALAPACK_PLARFG_VALUE(0.0, 0.0);

    plarfg_fill_desc(descx, 201);

    SCALAPACK_PLARFG_DIRECT_FN(&n, &direct_alpha, direct_x, &incx, &direct_tau);
    SCALAPACK_PLARFG_FN(&n, &wrapper_alpha, &iax, &jax, wrapper_x, &ix, &jx, descx, &incx, &wrapper_tau);

    SCALAPACK_PLARFG_ASSERT_EQ(wrapper_alpha, direct_alpha, SCALAPACK_PLARFG_LABEL " basic alpha");
    plarfg_assert_array_eq(wrapper_x, direct_x, 1, SCALAPACK_PLARFG_LABEL " basic x");
    SCALAPACK_PLARFG_ASSERT_EQ(wrapper_tau, direct_tau, SCALAPACK_PLARFG_LABEL " basic tau");
}

static void test_complex_alpha_zero_tail_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARFG_LABEL
              ": complex alpha with zero tail matches direct routine");

    int n = 2;
    int incx = 1;
    int iax = 17;
    int jax = 19;
    int ix = 21;
    int jx = 23;
    int descx[9];
    SCALAPACK_PLARFG_VALUE_TYPE direct_alpha = SCALAPACK_PLARFG_VALUE(1.0, 1.0);
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_alpha = SCALAPACK_PLARFG_VALUE(1.0, 1.0);
    SCALAPACK_PLARFG_VALUE_TYPE direct_x[1] = {SCALAPACK_PLARFG_VALUE(0.0, 0.0)};
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_x[1] = {SCALAPACK_PLARFG_VALUE(0.0, 0.0)};
    SCALAPACK_PLARFG_VALUE_TYPE direct_tau = SCALAPACK_PLARFG_VALUE(0.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_tau = SCALAPACK_PLARFG_VALUE(0.0, 0.0);

    plarfg_fill_desc(descx, 301);

    SCALAPACK_PLARFG_DIRECT_FN(&n, &direct_alpha, direct_x, &incx, &direct_tau);
    SCALAPACK_PLARFG_FN(&n, &wrapper_alpha, &iax, &jax, wrapper_x, &ix, &jx, descx, &incx, &wrapper_tau);

    SCALAPACK_PLARFG_ASSERT_EQ(wrapper_alpha, direct_alpha, SCALAPACK_PLARFG_LABEL " complex alpha");
    plarfg_assert_array_eq(wrapper_x, direct_x, 1, SCALAPACK_PLARFG_LABEL " complex x");
    SCALAPACK_PLARFG_ASSERT_EQ(wrapper_tau, direct_tau, SCALAPACK_PLARFG_LABEL " complex tau");
}

static void test_strided_input_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARFG_LABEL ": strided input matches direct routine");

    int n = 3;
    int incx = 2;
    int iax = 31;
    int jax = 33;
    int ix = 35;
    int jx = 37;
    int descx[9];
    SCALAPACK_PLARFG_VALUE_TYPE direct_alpha = SCALAPACK_PLARFG_VALUE(2.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_alpha = SCALAPACK_PLARFG_VALUE(2.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE direct_x[4] = {
        SCALAPACK_PLARFG_VALUE(1.0, 0.0),
        SCALAPACK_PLARFG_VALUE(9.0, 1.0),
        SCALAPACK_PLARFG_VALUE(2.0, 0.0),
        SCALAPACK_PLARFG_VALUE(8.0, 2.0)
    };
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_x[4] = {
        SCALAPACK_PLARFG_VALUE(1.0, 0.0),
        SCALAPACK_PLARFG_VALUE(9.0, 1.0),
        SCALAPACK_PLARFG_VALUE(2.0, 0.0),
        SCALAPACK_PLARFG_VALUE(8.0, 2.0)
    };
    SCALAPACK_PLARFG_VALUE_TYPE direct_tau = SCALAPACK_PLARFG_VALUE(0.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE wrapper_tau = SCALAPACK_PLARFG_VALUE(0.0, 0.0);

    plarfg_fill_desc(descx, 401);

    SCALAPACK_PLARFG_DIRECT_FN(&n, &direct_alpha, direct_x, &incx, &direct_tau);
    SCALAPACK_PLARFG_FN(&n, &wrapper_alpha, &iax, &jax, wrapper_x, &ix, &jx, descx, &incx, &wrapper_tau);

    SCALAPACK_PLARFG_ASSERT_EQ(wrapper_alpha, direct_alpha, SCALAPACK_PLARFG_LABEL " stride alpha");
    plarfg_assert_array_eq(wrapper_x, direct_x, 4, SCALAPACK_PLARFG_LABEL " stride x");
    SCALAPACK_PLARFG_ASSERT_EQ(wrapper_tau, direct_tau, SCALAPACK_PLARFG_LABEL " stride tau");
}

static void test_metadata_is_ignored(void) {
    TEST_CASE(SCALAPACK_PLARFG_LABEL
              ": descriptor and offset changes do not alter results");

    int n = 3;
    int incx = 2;
    int iax1 = 1;
    int jax1 = 1;
    int ix1 = 1;
    int jx1 = 1;
    int iax2 = 41;
    int jax2 = 43;
    int ix2 = 45;
    int jx2 = 47;
    int descx1[9];
    int descx2[9];
    SCALAPACK_PLARFG_VALUE_TYPE alpha1 = SCALAPACK_PLARFG_VALUE(2.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE alpha2 = SCALAPACK_PLARFG_VALUE(2.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE x1[4] = {
        SCALAPACK_PLARFG_VALUE(1.0, 0.0),
        SCALAPACK_PLARFG_VALUE(9.0, 1.0),
        SCALAPACK_PLARFG_VALUE(2.0, 0.0),
        SCALAPACK_PLARFG_VALUE(8.0, 2.0)
    };
    SCALAPACK_PLARFG_VALUE_TYPE x2[4] = {
        SCALAPACK_PLARFG_VALUE(1.0, 0.0),
        SCALAPACK_PLARFG_VALUE(9.0, 1.0),
        SCALAPACK_PLARFG_VALUE(2.0, 0.0),
        SCALAPACK_PLARFG_VALUE(8.0, 2.0)
    };
    SCALAPACK_PLARFG_VALUE_TYPE tau1 = SCALAPACK_PLARFG_VALUE(0.0, 0.0);
    SCALAPACK_PLARFG_VALUE_TYPE tau2 = SCALAPACK_PLARFG_VALUE(0.0, 0.0);

    plarfg_fill_desc(descx1, 501);
    plarfg_fill_desc(descx2, 1501);

    SCALAPACK_PLARFG_FN(&n, &alpha1, &iax1, &jax1, x1, &ix1, &jx1, descx1, &incx, &tau1);
    SCALAPACK_PLARFG_FN(&n, &alpha2, &iax2, &jax2, x2, &ix2, &jx2, descx2, &incx, &tau2);

    SCALAPACK_PLARFG_ASSERT_EQ(alpha1, alpha2, SCALAPACK_PLARFG_LABEL " ignored metadata alpha");
    plarfg_assert_array_eq(x1, x2, 4, SCALAPACK_PLARFG_LABEL " ignored metadata x");
    SCALAPACK_PLARFG_ASSERT_EQ(tau1, tau2, SCALAPACK_PLARFG_LABEL " ignored metadata tau");
}

int main(void) {
    test_n_equals_one_matches_direct_routine();
    test_basic_input_matches_direct_routine();
    test_complex_alpha_zero_tail_matches_direct_routine();
    test_strided_input_matches_direct_routine();
    test_metadata_is_ignored();
    print_test_summary(SCALAPACK_PLARFG_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}