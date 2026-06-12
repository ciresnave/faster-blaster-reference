#ifndef SCALAPACK_PGEMM_FN
#error SCALAPACK_PGEMM_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEMM_LABEL
#error SCALAPACK_PGEMM_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEMM_TYPE
#error SCALAPACK_PGEMM_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVALUE
#error SCALAPACK_PVALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEMM_ASSERT_EQ
#error SCALAPACK_PGEMM_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_no_transpose_accumulates_into_existing_output(void) {
    TEST_SUITE(SCALAPACK_PGEMM_LABEL " basic");
    TEST_CASE(SCALAPACK_PGEMM_LABEL ": no-transpose path accumulates into existing output");

    {
        char transa = 'N';
        char transb = 'N';
        int m = 2;
        int n = 2;
        int k = 3;
        SCALAPACK_PGEMM_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PGEMM_TYPE beta = SCALAPACK_PVALUE(1.0, 0.0);
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PGEMM_TYPE a[6] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(6.0, 0.0),
        };
        SCALAPACK_PGEMM_TYPE b[6] = {
            SCALAPACK_PVALUE(7.0, 0.0),
            SCALAPACK_PVALUE(8.0, 0.0),
            SCALAPACK_PVALUE(9.0, 0.0),
            SCALAPACK_PVALUE(10.0, 0.0),
            SCALAPACK_PVALUE(11.0, 0.0),
            SCALAPACK_PVALUE(12.0, 0.0),
        };
        SCALAPACK_PGEMM_TYPE c[4] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
        };

        SCALAPACK_PGEMM_FN(&transa, &transb, &m, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta,
                           c, &ic, &jc, descc);

        SCALAPACK_PGEMM_ASSERT_EQ(c[0], SCALAPACK_PVALUE(77.0, 0.0), SCALAPACK_PGEMM_LABEL " c00");
        SCALAPACK_PGEMM_ASSERT_EQ(c[1], SCALAPACK_PVALUE(102.0, 0.0), SCALAPACK_PGEMM_LABEL " c10");
        SCALAPACK_PGEMM_ASSERT_EQ(c[2], SCALAPACK_PVALUE(106.0, 0.0), SCALAPACK_PGEMM_LABEL " c01");
        SCALAPACK_PGEMM_ASSERT_EQ(c[3], SCALAPACK_PVALUE(140.0, 0.0), SCALAPACK_PGEMM_LABEL " c11");
    }
}

static void test_transpose_flags_drive_leading_dimensions_correctly(void) {
    TEST_CASE(SCALAPACK_PGEMM_LABEL ": transpose flags drive leading dimensions correctly");

    {
        char transa = 'T';
        char transb = 'T';
        int m = 2;
        int n = 2;
        int k = 3;
        SCALAPACK_PGEMM_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PGEMM_TYPE beta = SCALAPACK_PVALUE(0.0, 0.0);
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PGEMM_TYPE a[6] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(6.0, 0.0),
        };
        SCALAPACK_PGEMM_TYPE b[6] = {
            SCALAPACK_PVALUE(7.0, 0.0),
            SCALAPACK_PVALUE(8.0, 0.0),
            SCALAPACK_PVALUE(9.0, 0.0),
            SCALAPACK_PVALUE(10.0, 0.0),
            SCALAPACK_PVALUE(11.0, 0.0),
            SCALAPACK_PVALUE(12.0, 0.0),
        };
        SCALAPACK_PGEMM_TYPE c[4] = {
            SCALAPACK_PVALUE(-1.0, 0.0),
            SCALAPACK_PVALUE(-2.0, 0.0),
            SCALAPACK_PVALUE(-3.0, 0.0),
            SCALAPACK_PVALUE(-4.0, 0.0),
        };

        SCALAPACK_PGEMM_FN(&transa, &transb, &m, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta,
                           c, &ic, &jc, descc);

        SCALAPACK_PGEMM_ASSERT_EQ(c[0], SCALAPACK_PVALUE(58.0, 0.0), SCALAPACK_PGEMM_LABEL " tt c00");
        SCALAPACK_PGEMM_ASSERT_EQ(c[1], SCALAPACK_PVALUE(139.0, 0.0), SCALAPACK_PGEMM_LABEL " tt c10");
        SCALAPACK_PGEMM_ASSERT_EQ(c[2], SCALAPACK_PVALUE(64.0, 0.0), SCALAPACK_PGEMM_LABEL " tt c01");
        SCALAPACK_PGEMM_ASSERT_EQ(c[3], SCALAPACK_PVALUE(154.0, 0.0), SCALAPACK_PGEMM_LABEL " tt c11");
    }
}

static void test_offset_arguments_do_not_shift_matrix_bases(void) {
    TEST_CASE(SCALAPACK_PGEMM_LABEL ": offset arguments are ignored and do not shift matrix bases");

    {
        char transa = 'N';
        char transb = 'N';
        int m = 2;
        int n = 1;
        int k = 2;
        SCALAPACK_PGEMM_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PGEMM_TYPE beta = SCALAPACK_PVALUE(1.0, 0.0);
        int ia = 41;
        int ja = 42;
        int ib = 51;
        int jb = 52;
        int ic = 61;
        int jc = 62;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descb[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int descc[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        SCALAPACK_PGEMM_TYPE a[4] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(7.0, 0.0),
        };
        SCALAPACK_PGEMM_TYPE b[2] = {
            SCALAPACK_PVALUE(11.0, 0.0),
            SCALAPACK_PVALUE(13.0, 0.0),
        };
        SCALAPACK_PGEMM_TYPE c[2] = {
            SCALAPACK_PVALUE(17.0, 0.0),
            SCALAPACK_PVALUE(19.0, 0.0),
        };

        SCALAPACK_PGEMM_FN(&transa, &transb, &m, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta,
                           c, &ic, &jc, descc);

        SCALAPACK_PGEMM_ASSERT_EQ(c[0], SCALAPACK_PVALUE(104.0, 0.0), SCALAPACK_PGEMM_LABEL " offset c0");
        SCALAPACK_PGEMM_ASSERT_EQ(c[1], SCALAPACK_PVALUE(143.0, 0.0), SCALAPACK_PGEMM_LABEL " offset c1");
    }
}

static void test_zero_inner_dimension_quick_return_leaves_output_unchanged(void) {
    TEST_CASE(SCALAPACK_PGEMM_LABEL ": zero-k quick return leaves output unchanged");

    {
        char transa = 'N';
        char transb = 'N';
        int m = 2;
        int n = 2;
        int k = 0;
        SCALAPACK_PGEMM_TYPE alpha = SCALAPACK_PVALUE(5.0, -2.0);
        SCALAPACK_PGEMM_TYPE beta = SCALAPACK_PVALUE(1.0, 0.0);
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PGEMM_TYPE a[1] = {SCALAPACK_PVALUE(7.0, 0.0)};
        SCALAPACK_PGEMM_TYPE b[1] = {SCALAPACK_PVALUE(-2.0, 0.0)};
        SCALAPACK_PGEMM_TYPE c[4] = {
            SCALAPACK_PVALUE(5.0, 1.0),
            SCALAPACK_PVALUE(-3.0, 2.0),
            SCALAPACK_PVALUE(9.0, -4.0),
            SCALAPACK_PVALUE(-11.0, 6.0),
        };
        SCALAPACK_PGEMM_TYPE expected0 = c[0];
        SCALAPACK_PGEMM_TYPE expected1 = c[1];
        SCALAPACK_PGEMM_TYPE expected2 = c[2];
        SCALAPACK_PGEMM_TYPE expected3 = c[3];

        SCALAPACK_PGEMM_FN(&transa, &transb, &m, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta,
                           c, &ic, &jc, descc);

        SCALAPACK_PGEMM_ASSERT_EQ(c[0], expected0, SCALAPACK_PGEMM_LABEL " quick return c00");
        SCALAPACK_PGEMM_ASSERT_EQ(c[1], expected1, SCALAPACK_PGEMM_LABEL " quick return c10");
        SCALAPACK_PGEMM_ASSERT_EQ(c[2], expected2, SCALAPACK_PGEMM_LABEL " quick return c01");
        SCALAPACK_PGEMM_ASSERT_EQ(c[3], expected3, SCALAPACK_PGEMM_LABEL " quick return c11");
    }
}

int main(void) {
    reset_test_stats();
    test_no_transpose_accumulates_into_existing_output();
    test_transpose_flags_drive_leading_dimensions_correctly();
    test_offset_arguments_do_not_shift_matrix_bases();
    test_zero_inner_dimension_quick_return_leaves_output_unchanged();
    print_test_summary(SCALAPACK_PGEMM_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
