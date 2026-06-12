#ifndef SCALAPACK_PHEGST_FN
#error SCALAPACK_PHEGST_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGST_DIRECT_FN
#error SCALAPACK_PHEGST_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGST_LABEL
#error SCALAPACK_PHEGST_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGST_TYPE
#error SCALAPACK_PHEGST_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGST_REAL_TYPE
#error SCALAPACK_PHEGST_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGST_VALUE
#error SCALAPACK_PHEGST_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGST_ASSERT_COMPLEX_EQ
#error SCALAPACK_PHEGST_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGST_ASSERT_REAL_EQ
#error SCALAPACK_PHEGST_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void phegst_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void phegst_assert_complex_array_eq(const SCALAPACK_PHEGST_TYPE *actual,
                                           const SCALAPACK_PHEGST_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEGST_ASSERT_COMPLEX_EQ(actual[index], expected[index], label);
    }
}

static void test_upper_type1_matches_direct_and_ignores_offsets(void) {
    TEST_SUITE(SCALAPACK_PHEGST_LABEL " basic");
    TEST_CASE(SCALAPACK_PHEGST_LABEL ": upper type1 path matches direct call while offsets, descriptors, and scale are ignored");

    {
        int itype = 1;
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        int ldb = 3;
        int info_direct = -1;
        int info_wrapper = -1;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int desca[9];
        int descb[9];
        SCALAPACK_PHEGST_REAL_TYPE scale = (SCALAPACK_PHEGST_REAL_TYPE)123.0;
        SCALAPACK_PHEGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PHEGST_TYPE direct_a[9] = {
            SCALAPACK_PHEGST_VALUE(2.0, 0.0),  SCALAPACK_PHEGST_VALUE(1.0, -1.0),
            SCALAPACK_PHEGST_VALUE(3.0, 3.0),  SCALAPACK_PHEGST_VALUE(1.0, 1.0),
            SCALAPACK_PHEGST_VALUE(8.0, 0.0),  SCALAPACK_PHEGST_VALUE(2.0, 2.0),
            SCALAPACK_PHEGST_VALUE(3.0, -3.0), SCALAPACK_PHEGST_VALUE(2.0, -2.0),
            SCALAPACK_PHEGST_VALUE(18.0, 0.0),
        };
        SCALAPACK_PHEGST_TYPE wrapper_a[9];
        SCALAPACK_PHEGST_TYPE direct_b[9] = {
            SCALAPACK_PHEGST_VALUE(1.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(0.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(2.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(0.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(3.0, 0.0),
        };
        SCALAPACK_PHEGST_TYPE wrapper_b[9];

        phegst_fill_desc(desca, 100);
        phegst_fill_desc(descb, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PHEGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGST_LABEL " upper info");
        phegst_assert_complex_array_eq(wrapper_a, direct_a, 9, SCALAPACK_PHEGST_LABEL " upper a");
        phegst_assert_complex_array_eq(wrapper_b, direct_b, 9, SCALAPACK_PHEGST_LABEL " upper b");
        SCALAPACK_PHEGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PHEGST_LABEL " upper scale untouched");
    }
}

static void test_lower_type2_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHEGST_LABEL ": lower type2 path matches direct call and leaves scale untouched");

    {
        int itype = 2;
        char uplo = 'L';
        int n = 3;
        int lda = 3;
        int ldb = 3;
        int info_direct = -1;
        int info_wrapper = -1;
        int ia = 25;
        int ja = 30;
        int ib = 35;
        int jb = 40;
        int desca[9];
        int descb[9];
        SCALAPACK_PHEGST_REAL_TYPE scale = (SCALAPACK_PHEGST_REAL_TYPE)-77.0;
        SCALAPACK_PHEGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PHEGST_TYPE direct_a[9] = {
            SCALAPACK_PHEGST_VALUE(2.0, 0.0),  SCALAPACK_PHEGST_VALUE(1.0, -1.0),
            SCALAPACK_PHEGST_VALUE(3.0, 3.0),  SCALAPACK_PHEGST_VALUE(1.0, 1.0),
            SCALAPACK_PHEGST_VALUE(8.0, 0.0),  SCALAPACK_PHEGST_VALUE(2.0, 2.0),
            SCALAPACK_PHEGST_VALUE(3.0, -3.0), SCALAPACK_PHEGST_VALUE(2.0, -2.0),
            SCALAPACK_PHEGST_VALUE(18.0, 0.0),
        };
        SCALAPACK_PHEGST_TYPE wrapper_a[9];
        SCALAPACK_PHEGST_TYPE direct_b[9] = {
            SCALAPACK_PHEGST_VALUE(1.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(0.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(2.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(0.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(3.0, 0.0),
        };
        SCALAPACK_PHEGST_TYPE wrapper_b[9];

        phegst_fill_desc(desca, 300);
        phegst_fill_desc(descb, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PHEGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGST_LABEL " lower info");
        phegst_assert_complex_array_eq(wrapper_a, direct_a, 9, SCALAPACK_PHEGST_LABEL " lower a");
        phegst_assert_complex_array_eq(wrapper_b, direct_b, 9, SCALAPACK_PHEGST_LABEL " lower b");
        SCALAPACK_PHEGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PHEGST_LABEL " lower scale untouched");
    }
}

static void test_invalid_uplo_matches_direct_and_preserves_scale(void) {
    TEST_CASE(SCALAPACK_PHEGST_LABEL ": invalid uplo matches direct error path and preserves scale");

    {
        int itype = 1;
        char uplo = 'X';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 45;
        int ja = 50;
        int ib = 55;
        int jb = 60;
        int desca[9];
        int descb[9];
        SCALAPACK_PHEGST_REAL_TYPE scale = (SCALAPACK_PHEGST_REAL_TYPE)9.5;
        SCALAPACK_PHEGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PHEGST_TYPE direct_a[4] = {
            SCALAPACK_PHEGST_VALUE(2.0, 0.0), SCALAPACK_PHEGST_VALUE(1.0, -1.0),
            SCALAPACK_PHEGST_VALUE(1.0, 1.0), SCALAPACK_PHEGST_VALUE(3.0, 0.0),
        };
        SCALAPACK_PHEGST_TYPE wrapper_a[4];
        SCALAPACK_PHEGST_TYPE direct_b[4] = {
            SCALAPACK_PHEGST_VALUE(1.0, 0.0), SCALAPACK_PHEGST_VALUE(0.0, 0.0),
            SCALAPACK_PHEGST_VALUE(0.0, 0.0), SCALAPACK_PHEGST_VALUE(2.0, 0.0),
        };
        SCALAPACK_PHEGST_TYPE wrapper_b[4];

        phegst_fill_desc(desca, 500);
        phegst_fill_desc(descb, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PHEGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGST_LABEL " invalid info");
        phegst_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEGST_LABEL " invalid a");
        phegst_assert_complex_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PHEGST_LABEL " invalid b");
        SCALAPACK_PHEGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PHEGST_LABEL " invalid scale untouched");
    }
}

static void test_singleton_type3_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHEGST_LABEL ": singleton type3 path matches direct call and leaves scale untouched");

    {
        int itype = 3;
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int info_direct = -1;
        int info_wrapper = -1;
        int ia = 65;
        int ja = 70;
        int ib = 75;
        int jb = 80;
        int desca[9];
        int descb[9];
        SCALAPACK_PHEGST_REAL_TYPE scale = (SCALAPACK_PHEGST_REAL_TYPE)314.0;
        SCALAPACK_PHEGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PHEGST_TYPE direct_a[1] = {SCALAPACK_PHEGST_VALUE(4.0, 0.0)};
        SCALAPACK_PHEGST_TYPE wrapper_a[1];
        SCALAPACK_PHEGST_TYPE direct_b[1] = {SCALAPACK_PHEGST_VALUE(2.0, 0.0)};
        SCALAPACK_PHEGST_TYPE wrapper_b[1];

        phegst_fill_desc(desca, 700);
        phegst_fill_desc(descb, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PHEGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PHEGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGST_LABEL " singleton info");
        phegst_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PHEGST_LABEL " singleton a");
        phegst_assert_complex_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PHEGST_LABEL " singleton b");
        SCALAPACK_PHEGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PHEGST_LABEL " singleton scale untouched");
    }
}

int main(void) {
    srand(42);
    test_upper_type1_matches_direct_and_ignores_offsets();
    test_lower_type2_matches_direct();
    test_invalid_uplo_matches_direct_and_preserves_scale();
    test_singleton_type3_matches_direct();
    print_test_summary(SCALAPACK_PHEGST_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

/* End of scalapack_phegst_test_template.h */
