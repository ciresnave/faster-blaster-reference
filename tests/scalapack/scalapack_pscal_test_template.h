#ifndef SCALAPACK_PSCAL_FN
#error SCALAPACK_PSCAL_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_LABEL
#error SCALAPACK_PVECTOR_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_TYPE
#error SCALAPACK_PVECTOR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSCALAR_TYPE
#error SCALAPACK_PSCALAR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVALUE
#error SCALAPACK_PVALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVECTOR_ASSERT_EQ
#error SCALAPACK_PVECTOR_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_stride_scales_only_logical_elements(void) {
    TEST_SUITE(SCALAPACK_PVECTOR_LABEL " basic");
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": non-unit stride scales only logical elements");

    {
        int n = 3;
        SCALAPACK_PSCALAR_TYPE alpha = SCALAPACK_PVALUE(2.0, 0.0);
        int ix = 7;
        int jx = 9;
        int incx = 2;
        int descx[9] = {0};
        SCALAPACK_PVECTOR_TYPE x[5] = {
            SCALAPACK_PVALUE(1.0, 1.0),   SCALAPACK_PVALUE(-90.0, 0.0), SCALAPACK_PVALUE(-4.0, 2.0),
            SCALAPACK_PVALUE(-91.0, 0.0), SCALAPACK_PVALUE(12.0, -3.0),
        };

        SCALAPACK_PSCAL_FN(&n, &alpha, x, &ix, &jx, descx, &incx);

        SCALAPACK_PVECTOR_ASSERT_EQ(x[0], SCALAPACK_PVALUE(2.0, 2.0), SCALAPACK_PVECTOR_LABEL " scal x0");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[2], SCALAPACK_PVALUE(-8.0, 4.0), SCALAPACK_PVECTOR_LABEL " scal x2");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[4], SCALAPACK_PVALUE(24.0, -6.0), SCALAPACK_PVECTOR_LABEL " scal x4");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[1], SCALAPACK_PVALUE(-90.0, 0.0), SCALAPACK_PVECTOR_LABEL " gap x1");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[3], SCALAPACK_PVALUE(-91.0, 0.0), SCALAPACK_PVECTOR_LABEL " gap x3");
    }
}

static void test_zero_alpha_clears_only_logical_elements(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": zero alpha clears only logical elements");

    {
        int n = 2;
        SCALAPACK_PSCALAR_TYPE alpha = SCALAPACK_PVALUE(0.0, 0.0);
        int ix = 1;
        int jx = 1;
        int incx = 2;
        int descx[9] = {0};
        SCALAPACK_PVECTOR_TYPE x[4] = {
            SCALAPACK_PVALUE(2.0, -1.0),
            SCALAPACK_PVALUE(77.0, 0.0),
            SCALAPACK_PVALUE(5.0, 4.0),
            SCALAPACK_PVALUE(88.0, 0.0),
        };

        SCALAPACK_PSCAL_FN(&n, &alpha, x, &ix, &jx, descx, &incx);

        SCALAPACK_PVECTOR_ASSERT_EQ(x[0], SCALAPACK_PVALUE(0.0, 0.0), SCALAPACK_PVECTOR_LABEL " zero alpha x0");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[2], SCALAPACK_PVALUE(0.0, 0.0), SCALAPACK_PVECTOR_LABEL " zero alpha x2");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[1], SCALAPACK_PVALUE(77.0, 0.0), SCALAPACK_PVECTOR_LABEL " zero alpha gap x1");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[3], SCALAPACK_PVALUE(88.0, 0.0), SCALAPACK_PVECTOR_LABEL " zero alpha gap x3");
    }
}

static void test_offset_arguments_do_not_shift_the_base_pointer(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": offset arguments are ignored and do not shift the base pointer");

    {
        int n = 2;
        SCALAPACK_PSCALAR_TYPE alpha = SCALAPACK_PVALUE(-1.0, 0.0);
        int ix = 42;
        int jx = 24;
        int incx = 1;
        int descx[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        SCALAPACK_PVECTOR_TYPE x[2] = {
            SCALAPACK_PVALUE(9.0, 0.0),
            SCALAPACK_PVALUE(-2.0, 3.0),
        };

        SCALAPACK_PSCAL_FN(&n, &alpha, x, &ix, &jx, descx, &incx);

        SCALAPACK_PVECTOR_ASSERT_EQ(x[0], SCALAPACK_PVALUE(-9.0, 0.0), SCALAPACK_PVECTOR_LABEL " offset x0");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[1], SCALAPACK_PVALUE(2.0, -3.0), SCALAPACK_PVECTOR_LABEL " offset x1");
    }
}

static void test_zero_length_quick_return_leaves_vector_unchanged(void) {
    TEST_CASE(SCALAPACK_PVECTOR_LABEL ": n = 0 quick return leaves vector unchanged");

    {
        int n = 0;
        SCALAPACK_PSCALAR_TYPE alpha = SCALAPACK_PVALUE(5.0, -2.0);
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int descx[9] = {0};
        SCALAPACK_PVECTOR_TYPE x[2] = {
            SCALAPACK_PVALUE(5.0, 1.0),
            SCALAPACK_PVALUE(-3.0, 2.0),
        };
        SCALAPACK_PVECTOR_TYPE expected0 = x[0];
        SCALAPACK_PVECTOR_TYPE expected1 = x[1];

        SCALAPACK_PSCAL_FN(&n, &alpha, x, &ix, &jx, descx, &incx);

        SCALAPACK_PVECTOR_ASSERT_EQ(x[0], expected0, SCALAPACK_PVECTOR_LABEL " quick return x0");
        SCALAPACK_PVECTOR_ASSERT_EQ(x[1], expected1, SCALAPACK_PVECTOR_LABEL " quick return x1");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_stride_scales_only_logical_elements();
    test_zero_alpha_clears_only_logical_elements();
    test_offset_arguments_do_not_shift_the_base_pointer();
    test_zero_length_quick_return_leaves_vector_unchanged();
    print_test_summary(SCALAPACK_PVECTOR_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
