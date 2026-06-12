#ifndef SCALAPACK_PLACPY_FN
#error SCALAPACK_PLACPY_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLACPY_DIRECT_FN
#error SCALAPACK_PLACPY_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLACPY_LABEL
#error SCALAPACK_PLACPY_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLACPY_TYPE
#error SCALAPACK_PLACPY_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLACPY_VALUE
#error SCALAPACK_PLACPY_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLACPY_ASSERT_EQ
#error SCALAPACK_PLACPY_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void placpy_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void placpy_assert_array_eq(const SCALAPACK_PLACPY_TYPE *actual,
                                   const SCALAPACK_PLACPY_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PLACPY_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_full_copy_matches_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PLACPY_LABEL " basic");
    TEST_CASE(SCALAPACK_PLACPY_LABEL ": full copy matches direct call while offsets and descriptors are ignored");

    {
        char uplo = 'A';
        int m = 2;
        int n = 3;
        int lda = 2;
        int ldb = 2;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int desca[9];
        int descb[9];
        SCALAPACK_PLACPY_TYPE a[6] = {
            SCALAPACK_PLACPY_VALUE(1.0, 1.5),
            SCALAPACK_PLACPY_VALUE(2.0, 2.5),
            SCALAPACK_PLACPY_VALUE(3.0, 3.5),
            SCALAPACK_PLACPY_VALUE(4.0, 4.5),
            SCALAPACK_PLACPY_VALUE(5.0, 5.5),
            SCALAPACK_PLACPY_VALUE(6.0, 6.5),
        };
        SCALAPACK_PLACPY_TYPE direct_b[6] = {
            SCALAPACK_PLACPY_VALUE(-1.0, -1.0),
            SCALAPACK_PLACPY_VALUE(-1.0, -1.0),
            SCALAPACK_PLACPY_VALUE(-1.0, -1.0),
            SCALAPACK_PLACPY_VALUE(-1.0, -1.0),
            SCALAPACK_PLACPY_VALUE(-1.0, -1.0),
            SCALAPACK_PLACPY_VALUE(-1.0, -1.0),
        };
        SCALAPACK_PLACPY_TYPE wrapper_b[6];

        placpy_fill_desc(desca, 100);
        placpy_fill_desc(descb, 200);
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PLACPY_DIRECT_FN(&uplo, &m, &n, a, &lda, direct_b, &ldb);
        SCALAPACK_PLACPY_FN(&uplo, &m, &n, a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb);

        placpy_assert_array_eq(wrapper_b, direct_b, 6, SCALAPACK_PLACPY_LABEL " full b");
    }
}

static void test_upper_copy_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLACPY_LABEL ": upper copy matches direct call");

    {
        char uplo = 'U';
        int m = 3;
        int n = 3;
        int lda = 3;
        int ldb = 3;
        int ia = 25;
        int ja = 30;
        int ib = 35;
        int jb = 40;
        int desca[9];
        int descb[9];
        SCALAPACK_PLACPY_TYPE a[9] = {
            SCALAPACK_PLACPY_VALUE(1.0, 0.0),
            SCALAPACK_PLACPY_VALUE(2.0, 0.0),
            SCALAPACK_PLACPY_VALUE(3.0, 0.0),
            SCALAPACK_PLACPY_VALUE(4.0, 1.0),
            SCALAPACK_PLACPY_VALUE(5.0, 1.0),
            SCALAPACK_PLACPY_VALUE(6.0, 1.0),
            SCALAPACK_PLACPY_VALUE(7.0, 2.0),
            SCALAPACK_PLACPY_VALUE(8.0, 2.0),
            SCALAPACK_PLACPY_VALUE(9.0, 2.0),
        };
        SCALAPACK_PLACPY_TYPE direct_b[9];
        SCALAPACK_PLACPY_TYPE wrapper_b[9];

        for (int index = 0; index < 9; ++index) {
            direct_b[index] = SCALAPACK_PLACPY_VALUE(-5.0, -0.5);
            wrapper_b[index] = SCALAPACK_PLACPY_VALUE(-5.0, -0.5);
        }

        placpy_fill_desc(desca, 300);
        placpy_fill_desc(descb, 400);

        SCALAPACK_PLACPY_DIRECT_FN(&uplo, &m, &n, a, &lda, direct_b, &ldb);
        SCALAPACK_PLACPY_FN(&uplo, &m, &n, a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb);

        placpy_assert_array_eq(wrapper_b, direct_b, 9, SCALAPACK_PLACPY_LABEL " upper b");
    }
}

static void test_lower_copy_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLACPY_LABEL ": lower copy matches direct call with lowercase uplo");

    {
        char uplo = 'l';
        int m = 3;
        int n = 2;
        int lda = 3;
        int ldb = 3;
        int ia = 45;
        int ja = 50;
        int ib = 55;
        int jb = 60;
        int desca[9];
        int descb[9];
        SCALAPACK_PLACPY_TYPE a[6] = {
            SCALAPACK_PLACPY_VALUE(10.0, 1.0),
            SCALAPACK_PLACPY_VALUE(20.0, 2.0),
            SCALAPACK_PLACPY_VALUE(30.0, 3.0),
            SCALAPACK_PLACPY_VALUE(40.0, 4.0),
            SCALAPACK_PLACPY_VALUE(50.0, 5.0),
            SCALAPACK_PLACPY_VALUE(60.0, 6.0),
        };
        SCALAPACK_PLACPY_TYPE direct_b[6];
        SCALAPACK_PLACPY_TYPE wrapper_b[6];

        for (int index = 0; index < 6; ++index) {
            direct_b[index] = SCALAPACK_PLACPY_VALUE(-7.0, -1.0);
            wrapper_b[index] = SCALAPACK_PLACPY_VALUE(-7.0, -1.0);
        }

        placpy_fill_desc(desca, 500);
        placpy_fill_desc(descb, 600);

        SCALAPACK_PLACPY_DIRECT_FN(&uplo, &m, &n, a, &lda, direct_b, &ldb);
        SCALAPACK_PLACPY_FN(&uplo, &m, &n, a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb);

        placpy_assert_array_eq(wrapper_b, direct_b, 6, SCALAPACK_PLACPY_LABEL " lower b");
    }
}

static void test_zero_size_matches_direct(void) {
    TEST_CASE(SCALAPACK_PLACPY_LABEL ": zero-size quick return matches direct call");

    {
        char uplo = 'A';
        int m = 0;
        int n = 2;
        int lda = 1;
        int ldb = 1;
        int ia = 65;
        int ja = 70;
        int ib = 75;
        int jb = 80;
        int desca[9];
        int descb[9];
        SCALAPACK_PLACPY_TYPE a[1] = {SCALAPACK_PLACPY_VALUE(1.0, 2.0)};
        SCALAPACK_PLACPY_TYPE direct_b[1] = {SCALAPACK_PLACPY_VALUE(8.0, 9.0)};
        SCALAPACK_PLACPY_TYPE wrapper_b[1] = {SCALAPACK_PLACPY_VALUE(8.0, 9.0)};

        placpy_fill_desc(desca, 700);
        placpy_fill_desc(descb, 800);

        SCALAPACK_PLACPY_DIRECT_FN(&uplo, &m, &n, a, &lda, direct_b, &ldb);
        SCALAPACK_PLACPY_FN(&uplo, &m, &n, a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb);

        placpy_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PLACPY_LABEL " zero-size b");
    }
}

int main(void) {
    srand(42);
    test_full_copy_matches_direct_and_ignore_offsets();
    test_upper_copy_matches_direct();
    test_lower_copy_matches_direct();
    test_zero_size_matches_direct();
    print_test_summary(SCALAPACK_PLACPY_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

/* End of scalapack_placpy_test_template.h */