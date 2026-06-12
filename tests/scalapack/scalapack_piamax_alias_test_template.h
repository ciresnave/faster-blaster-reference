#ifndef SCALAPACK_PIAMAX_FN
#error SCALAPACK_PIAMAX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PIAMAX_ALIAS_FN
#error SCALAPACK_PIAMAX_ALIAS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PIAMAX_LABEL
#error SCALAPACK_PIAMAX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PIAMAX_VALUE_TYPE
#error SCALAPACK_PIAMAX_VALUE_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PIAMAX_VALUE
#error SCALAPACK_PIAMAX_VALUE must be defined before including this template.
#endif

#include "../test_common.h"

static void piamax_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 5;
    }
}

static void test_alias_matches_underscore_on_unique_max(void) {
    TEST_SUITE(SCALAPACK_PIAMAX_LABEL " basic");
    TEST_CASE(SCALAPACK_PIAMAX_LABEL ": alias matches underscore on a unique maximum");

    int n = 5;
    int ix = 2;
    int jx = 4;
    int incx = 1;
    int descx[9];
    int direct_index = 0;
    int alias_index = 0;
    SCALAPACK_PIAMAX_VALUE_TYPE x[5] = {
        SCALAPACK_PIAMAX_VALUE(1.0, 0.0),
        SCALAPACK_PIAMAX_VALUE(-3.0, 0.5),
        SCALAPACK_PIAMAX_VALUE(2.0, 1.0),
        SCALAPACK_PIAMAX_VALUE(8.0, 6.0),
        SCALAPACK_PIAMAX_VALUE(-4.0, -2.0)
    };

    piamax_fill_desc(descx, 101);

    SCALAPACK_PIAMAX_FN(&n, &direct_index, x, &ix, &jx, descx, &incx);
    SCALAPACK_PIAMAX_ALIAS_FN(&n, &alias_index, x, &ix, &jx, descx, &incx);

    ASSERT_EQ_INT(alias_index, direct_index, SCALAPACK_PIAMAX_LABEL " unique max");
}

static void test_alias_matches_underscore_on_strided_input(void) {
    TEST_CASE(SCALAPACK_PIAMAX_LABEL ": alias matches underscore on strided input");

    int n = 3;
    int ix = 1;
    int jx = 1;
    int incx = 2;
    int descx[9];
    int direct_index = 0;
    int alias_index = 0;
    SCALAPACK_PIAMAX_VALUE_TYPE x[5] = {
        SCALAPACK_PIAMAX_VALUE(1.0, 0.0),
        SCALAPACK_PIAMAX_VALUE(99.0, 99.0),
        SCALAPACK_PIAMAX_VALUE(-2.0, 0.0),
        SCALAPACK_PIAMAX_VALUE(77.0, -77.0),
        SCALAPACK_PIAMAX_VALUE(9.0, 12.0)
    };

    piamax_fill_desc(descx, 201);

    SCALAPACK_PIAMAX_FN(&n, &direct_index, x, &ix, &jx, descx, &incx);
    SCALAPACK_PIAMAX_ALIAS_FN(&n, &alias_index, x, &ix, &jx, descx, &incx);

    ASSERT_EQ_INT(alias_index, direct_index, SCALAPACK_PIAMAX_LABEL " strided");
}

int main(void) {
    test_alias_matches_underscore_on_unique_max();
    test_alias_matches_underscore_on_strided_input();
    print_test_summary(SCALAPACK_PIAMAX_LABEL);
    return global_stats.failed_tests > 0 ? 1 : 0;
}