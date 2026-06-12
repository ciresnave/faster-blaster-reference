#ifndef SCALAPACK_PROT_FN
#error SCALAPACK_PROT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PROT_ALIAS_FN
#error SCALAPACK_PROT_ALIAS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PROT_LABEL
#error SCALAPACK_PROT_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PROT_TYPE
#error SCALAPACK_PROT_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PROT_VALUE
#error SCALAPACK_PROT_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PROT_ASSERT_EQ
#error SCALAPACK_PROT_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void prot_fill_desc(int desc[9], int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index * 3;
    }
}

static void prot_assert_array_eq(const SCALAPACK_PROT_TYPE *actual,
                                 const SCALAPACK_PROT_TYPE *expected,
                                 int count,
                                 const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PROT_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_swap_rotation_matches_alias_and_expected(void) {
    TEST_SUITE(SCALAPACK_PROT_LABEL " basic");
    TEST_CASE(SCALAPACK_PROT_LABEL ": alias matches underscore on a swap rotation");

    int n = 3;
    int ix = 1;
    int jx = 1;
    int iy = 1;
    int jy = 1;
    int incx = 1;
    int incy = 1;
    int descx[9];
    int descy[9];
    SCALAPACK_PROT_TYPE c = SCALAPACK_PROT_VALUE(0.0);
    SCALAPACK_PROT_TYPE s = SCALAPACK_PROT_VALUE(1.0);
    SCALAPACK_PROT_TYPE direct_x[3] = {
        SCALAPACK_PROT_VALUE(1.0),
        SCALAPACK_PROT_VALUE(2.0),
        SCALAPACK_PROT_VALUE(3.0)
    };
    SCALAPACK_PROT_TYPE direct_y[3] = {
        SCALAPACK_PROT_VALUE(4.0),
        SCALAPACK_PROT_VALUE(5.0),
        SCALAPACK_PROT_VALUE(6.0)
    };
    SCALAPACK_PROT_TYPE alias_x[3];
    SCALAPACK_PROT_TYPE alias_y[3];
    const SCALAPACK_PROT_TYPE expected_x[3] = {
        SCALAPACK_PROT_VALUE(4.0),
        SCALAPACK_PROT_VALUE(5.0),
        SCALAPACK_PROT_VALUE(6.0)
    };
    const SCALAPACK_PROT_TYPE expected_y[3] = {
        SCALAPACK_PROT_VALUE(-1.0),
        SCALAPACK_PROT_VALUE(-2.0),
        SCALAPACK_PROT_VALUE(-3.0)
    };

    prot_fill_desc(descx, 101);
    prot_fill_desc(descy, 201);
    memcpy(alias_x, direct_x, sizeof(direct_x));
    memcpy(alias_y, direct_y, sizeof(direct_y));

    SCALAPACK_PROT_FN(&n, direct_x, &ix, &jx, descx, &incx, direct_y, &iy, &jy, descy, &incy, &c, &s);
    SCALAPACK_PROT_ALIAS_FN(&n, alias_x, &ix, &jx, descx, &incx, alias_y, &iy, &jy, descy, &incy, &c, &s);

    prot_assert_array_eq(alias_x, direct_x, 3, SCALAPACK_PROT_LABEL " alias swap x");
    prot_assert_array_eq(alias_y, direct_y, 3, SCALAPACK_PROT_LABEL " alias swap y");
    prot_assert_array_eq(direct_x, expected_x, 3, SCALAPACK_PROT_LABEL " expected swap x");
    prot_assert_array_eq(direct_y, expected_y, 3, SCALAPACK_PROT_LABEL " expected swap y");
}

static void test_strided_rotation_matches_alias_and_expected(void) {
    TEST_CASE(SCALAPACK_PROT_LABEL ": alias matches underscore on a strided rotation");

    int n = 2;
    int ix = 3;
    int jx = 5;
    int iy = 7;
    int jy = 9;
    int incx = 2;
    int incy = 2;
    int descx[9];
    int descy[9];
    SCALAPACK_PROT_TYPE c = SCALAPACK_PROT_VALUE(0.6);
    SCALAPACK_PROT_TYPE s = SCALAPACK_PROT_VALUE(0.8);
    SCALAPACK_PROT_TYPE direct_x[4] = {
        SCALAPACK_PROT_VALUE(1.0),
        SCALAPACK_PROT_VALUE(99.0),
        SCALAPACK_PROT_VALUE(2.0),
        SCALAPACK_PROT_VALUE(99.0)
    };
    SCALAPACK_PROT_TYPE direct_y[4] = {
        SCALAPACK_PROT_VALUE(3.0),
        SCALAPACK_PROT_VALUE(88.0),
        SCALAPACK_PROT_VALUE(4.0),
        SCALAPACK_PROT_VALUE(88.0)
    };
    SCALAPACK_PROT_TYPE alias_x[4];
    SCALAPACK_PROT_TYPE alias_y[4];
    const SCALAPACK_PROT_TYPE expected_x[4] = {
        SCALAPACK_PROT_VALUE(3.0),
        SCALAPACK_PROT_VALUE(99.0),
        SCALAPACK_PROT_VALUE(4.4),
        SCALAPACK_PROT_VALUE(99.0)
    };
    const SCALAPACK_PROT_TYPE expected_y[4] = {
        SCALAPACK_PROT_VALUE(1.0),
        SCALAPACK_PROT_VALUE(88.0),
        SCALAPACK_PROT_VALUE(0.8),
        SCALAPACK_PROT_VALUE(88.0)
    };

    prot_fill_desc(descx, 301);
    prot_fill_desc(descy, 401);
    memcpy(alias_x, direct_x, sizeof(direct_x));
    memcpy(alias_y, direct_y, sizeof(direct_y));

    SCALAPACK_PROT_FN(&n, direct_x, &ix, &jx, descx, &incx, direct_y, &iy, &jy, descy, &incy, &c, &s);
    SCALAPACK_PROT_ALIAS_FN(&n, alias_x, &ix, &jx, descx, &incx, alias_y, &iy, &jy, descy, &incy, &c, &s);

    prot_assert_array_eq(alias_x, direct_x, 4, SCALAPACK_PROT_LABEL " alias strided x");
    prot_assert_array_eq(alias_y, direct_y, 4, SCALAPACK_PROT_LABEL " alias strided y");
    prot_assert_array_eq(direct_x, expected_x, 4, SCALAPACK_PROT_LABEL " expected strided x");
    prot_assert_array_eq(direct_y, expected_y, 4, SCALAPACK_PROT_LABEL " expected strided y");
}

int main(void) {
    test_swap_rotation_matches_alias_and_expected();
    test_strided_rotation_matches_alias_and_expected();
    print_test_summary(SCALAPACK_PROT_LABEL);
    return global_stats.failed_tests > 0 ? 1 : 0;
}