#ifndef SCALAPACK_PLARTG_FN
#error SCALAPACK_PLARTG_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_DIRECT_FN
#error SCALAPACK_PLARTG_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_LABEL
#error SCALAPACK_PLARTG_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_REAL_TYPE
#error SCALAPACK_PLARTG_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_COMPLEX_TYPE
#error SCALAPACK_PLARTG_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_VALUE
#error SCALAPACK_PLARTG_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_ASSERT_REAL_EQ
#error SCALAPACK_PLARTG_ASSERT_REAL_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_ASSERT_COMPLEX_EQ
#error SCALAPACK_PLARTG_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void assert_plartg_outputs_equal(SCALAPACK_PLARTG_REAL_TYPE actual_cs,
                                        SCALAPACK_PLARTG_REAL_TYPE expected_cs,
                                        SCALAPACK_PLARTG_COMPLEX_TYPE actual_sn,
                                        SCALAPACK_PLARTG_COMPLEX_TYPE expected_sn,
                                        SCALAPACK_PLARTG_COMPLEX_TYPE actual_r,
                                        SCALAPACK_PLARTG_COMPLEX_TYPE expected_r,
                                        const char *label_prefix) {
    SCALAPACK_PLARTG_ASSERT_REAL_EQ(actual_cs, expected_cs, label_prefix);
    SCALAPACK_PLARTG_ASSERT_COMPLEX_EQ(actual_sn, expected_sn, label_prefix);
    SCALAPACK_PLARTG_ASSERT_COMPLEX_EQ(actual_r, expected_r, label_prefix);
}

static void run_plartg_case(SCALAPACK_PLARTG_COMPLEX_TYPE f,
                            SCALAPACK_PLARTG_COMPLEX_TYPE g,
                            int ictxt,
                            SCALAPACK_PLARTG_REAL_TYPE *wrapper_cs,
                            SCALAPACK_PLARTG_COMPLEX_TYPE *wrapper_sn,
                            SCALAPACK_PLARTG_COMPLEX_TYPE *wrapper_r,
                            SCALAPACK_PLARTG_REAL_TYPE *direct_cs,
                            SCALAPACK_PLARTG_COMPLEX_TYPE *direct_sn,
                            SCALAPACK_PLARTG_COMPLEX_TYPE *direct_r) {
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_f = f;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_g = g;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_f = f;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_g = g;

    *wrapper_cs = (SCALAPACK_PLARTG_REAL_TYPE)0;
    *wrapper_sn = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    *wrapper_r = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    *direct_cs = (SCALAPACK_PLARTG_REAL_TYPE)0;
    *direct_sn = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    *direct_r = SCALAPACK_PLARTG_VALUE(0.0, 0.0);

    SCALAPACK_PLARTG_FN(&wrapper_f, &wrapper_g, wrapper_cs, wrapper_sn, wrapper_r, &ictxt);
    SCALAPACK_PLARTG_DIRECT_FN(&direct_f, &direct_g, direct_cs, direct_sn, direct_r);
}

static void test_g_zero_matches_direct_routine(void) {
    TEST_SUITE(SCALAPACK_PLARTG_LABEL " basic");
    TEST_CASE(SCALAPACK_PLARTG_LABEL ": g zero matches direct routine");

    SCALAPACK_PLARTG_COMPLEX_TYPE f = SCALAPACK_PLARTG_VALUE(3.0, 0.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE g = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    SCALAPACK_PLARTG_REAL_TYPE wrapper_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_r;
    SCALAPACK_PLARTG_REAL_TYPE direct_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_r;

    run_plartg_case(f, g, 0, &wrapper_cs, &wrapper_sn, &wrapper_r, &direct_cs, &direct_sn, &direct_r);

    assert_plartg_outputs_equal(wrapper_cs, direct_cs, wrapper_sn, direct_sn, wrapper_r, direct_r,
                                SCALAPACK_PLARTG_LABEL " g-zero");
}

static void test_f_zero_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARTG_LABEL ": f zero matches direct routine");

    SCALAPACK_PLARTG_COMPLEX_TYPE f = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE g = SCALAPACK_PLARTG_VALUE(3.0, -4.0);
    SCALAPACK_PLARTG_REAL_TYPE wrapper_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_r;
    SCALAPACK_PLARTG_REAL_TYPE direct_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_r;

    run_plartg_case(f, g, 7, &wrapper_cs, &wrapper_sn, &wrapper_r, &direct_cs, &direct_sn, &direct_r);

    assert_plartg_outputs_equal(wrapper_cs, direct_cs, wrapper_sn, direct_sn, wrapper_r, direct_r,
                                SCALAPACK_PLARTG_LABEL " f-zero");
}

static void test_both_zero_quick_return_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARTG_LABEL ": quick return when both inputs are zero matches direct routine");

    SCALAPACK_PLARTG_COMPLEX_TYPE f = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE g = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    SCALAPACK_PLARTG_REAL_TYPE wrapper_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_r;
    SCALAPACK_PLARTG_REAL_TYPE direct_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_r;

    run_plartg_case(f, g, 9, &wrapper_cs, &wrapper_sn, &wrapper_r, &direct_cs, &direct_sn, &direct_r);

    assert_plartg_outputs_equal(wrapper_cs, direct_cs, wrapper_sn, direct_sn, wrapper_r, direct_r,
                                SCALAPACK_PLARTG_LABEL " both-zero");
}

static void test_general_input_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARTG_LABEL ": general complex input matches direct routine");

    SCALAPACK_PLARTG_COMPLEX_TYPE f = SCALAPACK_PLARTG_VALUE(3.0, 4.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE g = SCALAPACK_PLARTG_VALUE(1.0, -2.0);
    SCALAPACK_PLARTG_REAL_TYPE wrapper_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_r;
    SCALAPACK_PLARTG_REAL_TYPE direct_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_r;

    run_plartg_case(f, g, 11, &wrapper_cs, &wrapper_sn, &wrapper_r, &direct_cs, &direct_sn, &direct_r);

    assert_plartg_outputs_equal(wrapper_cs, direct_cs, wrapper_sn, direct_sn, wrapper_r, direct_r,
                                SCALAPACK_PLARTG_LABEL " general");
}

static void test_large_scaled_input_matches_direct_routine(void) {
    TEST_CASE(SCALAPACK_PLARTG_LABEL ": scaled input matches direct routine");

    SCALAPACK_PLARTG_COMPLEX_TYPE f = SCALAPACK_PLARTG_VALUE(SCALAPACK_PLARTG_LARGE_F_REAL,
                                                              SCALAPACK_PLARTG_LARGE_F_IMAG);
    SCALAPACK_PLARTG_COMPLEX_TYPE g = SCALAPACK_PLARTG_VALUE(SCALAPACK_PLARTG_LARGE_G_REAL,
                                                              SCALAPACK_PLARTG_LARGE_G_IMAG);
    SCALAPACK_PLARTG_REAL_TYPE wrapper_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE wrapper_r;
    SCALAPACK_PLARTG_REAL_TYPE direct_cs;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_sn;
    SCALAPACK_PLARTG_COMPLEX_TYPE direct_r;

    run_plartg_case(f, g, 13, &wrapper_cs, &wrapper_sn, &wrapper_r, &direct_cs, &direct_sn, &direct_r);

    assert_plartg_outputs_equal(wrapper_cs, direct_cs, wrapper_sn, direct_sn, wrapper_r, direct_r,
                                SCALAPACK_PLARTG_LABEL " scaled");
}

static void test_context_is_ignored(void) {
    TEST_CASE(SCALAPACK_PLARTG_LABEL ": ictxt changes do not alter results");

    SCALAPACK_PLARTG_COMPLEX_TYPE f1 = SCALAPACK_PLARTG_VALUE(3.0, 4.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE g1 = SCALAPACK_PLARTG_VALUE(1.0, -2.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE f2 = f1;
    SCALAPACK_PLARTG_COMPLEX_TYPE g2 = g1;
    int ictxt1 = 0;
    int ictxt2 = 97;
    SCALAPACK_PLARTG_REAL_TYPE cs1 = (SCALAPACK_PLARTG_REAL_TYPE)0;
    SCALAPACK_PLARTG_REAL_TYPE cs2 = (SCALAPACK_PLARTG_REAL_TYPE)0;
    SCALAPACK_PLARTG_COMPLEX_TYPE sn1 = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE sn2 = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE r1 = SCALAPACK_PLARTG_VALUE(0.0, 0.0);
    SCALAPACK_PLARTG_COMPLEX_TYPE r2 = SCALAPACK_PLARTG_VALUE(0.0, 0.0);

    SCALAPACK_PLARTG_FN(&f1, &g1, &cs1, &sn1, &r1, &ictxt1);
    SCALAPACK_PLARTG_FN(&f2, &g2, &cs2, &sn2, &r2, &ictxt2);

    assert_plartg_outputs_equal(cs1, cs2, sn1, sn2, r1, r2, SCALAPACK_PLARTG_LABEL " ictxt");
}

int main(void) {
    test_g_zero_matches_direct_routine();
    test_f_zero_matches_direct_routine();
    test_both_zero_quick_return_matches_direct_routine();
    test_general_input_matches_direct_routine();
    test_large_scaled_input_matches_direct_routine();
    test_context_is_ignored();
    print_test_summary(SCALAPACK_PLARTG_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
