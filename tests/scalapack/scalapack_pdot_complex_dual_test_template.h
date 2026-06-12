#ifndef SCALAPACK_PDOTU_FN
#error SCALAPACK_PDOTU_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOTC_FN
#error SCALAPACK_PDOTC_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_LABEL
#error SCALAPACK_PDOT_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_TYPE
#error SCALAPACK_PDOT_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_VALUE
#error SCALAPACK_PDOT_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_ASSERT_EQ
#error SCALAPACK_PDOT_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_DOTU_STRIDED
#error SCALAPACK_PDOT_EXPECT_DOTU_STRIDED must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_DOTC_STRIDED
#error SCALAPACK_PDOT_EXPECT_DOTC_STRIDED must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_DOTU_DISTINCT
#error SCALAPACK_PDOT_EXPECT_DOTU_DISTINCT must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_DOTC_DISTINCT
#error SCALAPACK_PDOT_EXPECT_DOTC_DISTINCT must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_DOTU_OFFSET
#error SCALAPACK_PDOT_EXPECT_DOTU_OFFSET must be defined before including this template.
#endif

#ifndef SCALAPACK_PDOT_EXPECT_DOTC_OFFSET
#error SCALAPACK_PDOT_EXPECT_DOTC_OFFSET must be defined before including this template.
#endif

#include "../test_common.h"

static void test_non_unit_stride_covers_unconjugated_and_conjugated_paths(void) {
    TEST_SUITE(SCALAPACK_PDOT_LABEL " basic");
    TEST_CASE(SCALAPACK_PDOT_LABEL ": non-unit stride covers unconjugated and conjugated paths");

    {
        int n = 3;
        int ix = 7;
        int jx = 9;
        int iy = 5;
        int jy = 3;
        int incx = 2;
        int incy = 2;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PDOT_TYPE dotu = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE dotc = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE x[5] = {
            SCALAPACK_PDOT_VALUE(1.0, 1.0),   SCALAPACK_PDOT_VALUE(-90.0, 0.0), SCALAPACK_PDOT_VALUE(-4.0, 2.0),
            SCALAPACK_PDOT_VALUE(-91.0, 0.0), SCALAPACK_PDOT_VALUE(12.0, -3.0),
        };
        SCALAPACK_PDOT_TYPE y[6] = {
            SCALAPACK_PDOT_VALUE(-7.0, 0.0), SCALAPACK_PDOT_VALUE(33.0, 0.0), SCALAPACK_PDOT_VALUE(8.0, -1.0),
            SCALAPACK_PDOT_VALUE(44.0, 0.0), SCALAPACK_PDOT_VALUE(6.0, 5.0),  SCALAPACK_PDOT_VALUE(55.0, 0.0),
        };

#ifdef SCALAPACK_PDOT_ALIAS_FN
        SCALAPACK_PDOT_ALIAS_FN(&n, &dotu, &dotc, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
#else
        SCALAPACK_PDOTU_FN(&n, &dotu, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        SCALAPACK_PDOTC_FN(&n, &dotc, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
#endif

        SCALAPACK_PDOT_ASSERT_EQ(dotu, SCALAPACK_PDOT_EXPECT_DOTU_STRIDED, SCALAPACK_PDOT_LABEL " dotu stride");
        SCALAPACK_PDOT_ASSERT_EQ(dotc, SCALAPACK_PDOT_EXPECT_DOTC_STRIDED, SCALAPACK_PDOT_LABEL " dotc stride");
    }
}

static void test_distinct_source_strides_cover_both_dot_variants(void) {
    TEST_CASE(SCALAPACK_PDOT_LABEL ": distinct source strides cover both dot variants");

    {
        int n = 2;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 2;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PDOT_TYPE dotu = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE dotc = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE x[3] = {
            SCALAPACK_PDOT_VALUE(2.0, -1.0),
            SCALAPACK_PDOT_VALUE(77.0, 0.0),
            SCALAPACK_PDOT_VALUE(5.0, 4.0),
        };
        SCALAPACK_PDOT_TYPE y[3] = {
            SCALAPACK_PDOT_VALUE(10.0, 0.0),
            SCALAPACK_PDOT_VALUE(-1.0, 1.0),
            SCALAPACK_PDOT_VALUE(99.0, 0.0),
        };

#ifdef SCALAPACK_PDOT_ALIAS_FN
        SCALAPACK_PDOT_ALIAS_FN(&n, &dotu, &dotc, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
#else
        SCALAPACK_PDOTU_FN(&n, &dotu, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        SCALAPACK_PDOTC_FN(&n, &dotc, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
#endif

        SCALAPACK_PDOT_ASSERT_EQ(dotu, SCALAPACK_PDOT_EXPECT_DOTU_DISTINCT,
                                 SCALAPACK_PDOT_LABEL " dotu distinct stride");
        SCALAPACK_PDOT_ASSERT_EQ(dotc, SCALAPACK_PDOT_EXPECT_DOTC_DISTINCT,
                                 SCALAPACK_PDOT_LABEL " dotc distinct stride");
    }
}

static void test_offset_arguments_do_not_shift_either_complex_dot_path(void) {
    TEST_CASE(SCALAPACK_PDOT_LABEL ": offset arguments are ignored for both complex dot paths");

    {
        int n = 2;
        int ix = 42;
        int jx = 24;
        int iy = 19;
        int jy = 17;
        int incx = 1;
        int incy = 1;
        int descx[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descy[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        SCALAPACK_PDOT_TYPE dotu = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE dotc = SCALAPACK_PDOT_VALUE(-123.0, 0.0);
        SCALAPACK_PDOT_TYPE x[2] = {
            SCALAPACK_PDOT_VALUE(9.0, 0.0),
            SCALAPACK_PDOT_VALUE(-2.0, 3.0),
        };
        SCALAPACK_PDOT_TYPE y[2] = {
            SCALAPACK_PDOT_VALUE(1.0, -1.0),
            SCALAPACK_PDOT_VALUE(7.0, 0.0),
        };

#ifdef SCALAPACK_PDOT_ALIAS_FN
        SCALAPACK_PDOT_ALIAS_FN(&n, &dotu, &dotc, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
#else
        SCALAPACK_PDOTU_FN(&n, &dotu, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        SCALAPACK_PDOTC_FN(&n, &dotc, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
#endif

        SCALAPACK_PDOT_ASSERT_EQ(dotu, SCALAPACK_PDOT_EXPECT_DOTU_OFFSET, SCALAPACK_PDOT_LABEL " dotu offset");
        SCALAPACK_PDOT_ASSERT_EQ(dotc, SCALAPACK_PDOT_EXPECT_DOTC_OFFSET, SCALAPACK_PDOT_LABEL " dotc offset");
    }
}

static void test_zero_length_quick_return_sets_both_complex_dot_results_to_zero(void) {
    TEST_CASE(SCALAPACK_PDOT_LABEL ": n = 0 quick return sets both complex dot results to zero");

    {
        int n = 0;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PDOT_TYPE dotu = SCALAPACK_PDOT_VALUE(77.0, 1.0);
        SCALAPACK_PDOT_TYPE dotc = SCALAPACK_PDOT_VALUE(88.0, 2.0);
        SCALAPACK_PDOT_TYPE x[1] = {SCALAPACK_PDOT_VALUE(7.0, -2.0)};
        SCALAPACK_PDOT_TYPE y[1] = {SCALAPACK_PDOT_VALUE(-2.0, 3.0)};

#ifdef SCALAPACK_PDOT_ALIAS_FN
        SCALAPACK_PDOT_ALIAS_FN(&n, &dotu, &dotc, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
#else
        SCALAPACK_PDOTU_FN(&n, &dotu, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
        SCALAPACK_PDOTC_FN(&n, &dotc, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy);
#endif

        SCALAPACK_PDOT_ASSERT_EQ(dotu, SCALAPACK_PDOT_VALUE(0.0, 0.0), SCALAPACK_PDOT_LABEL " dotu quick return");
        SCALAPACK_PDOT_ASSERT_EQ(dotc, SCALAPACK_PDOT_VALUE(0.0, 0.0), SCALAPACK_PDOT_LABEL " dotc quick return");
    }
}

int main(void) {
    reset_test_stats();
    test_non_unit_stride_covers_unconjugated_and_conjugated_paths();
    test_distinct_source_strides_cover_both_dot_variants();
    test_offset_arguments_do_not_shift_either_complex_dot_path();
    test_zero_length_quick_return_sets_both_complex_dot_results_to_zero();
    print_test_summary(SCALAPACK_PDOT_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
