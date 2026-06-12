#ifndef SCALAPACK_PSYGST_FN
#error SCALAPACK_PSYGST_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGST_DIRECT_FN
#error SCALAPACK_PSYGST_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGST_LABEL
#error SCALAPACK_PSYGST_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGST_TYPE
#error SCALAPACK_PSYGST_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGST_REAL_TYPE
#error SCALAPACK_PSYGST_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGST_VALUE
#error SCALAPACK_PSYGST_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGST_ASSERT_EQ
#error SCALAPACK_PSYGST_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYGST_ASSERT_REAL_EQ
#error SCALAPACK_PSYGST_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void psygst_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void psygst_assert_array_eq(const SCALAPACK_PSYGST_TYPE *actual,
                                   const SCALAPACK_PSYGST_TYPE *expected,
                                   int count,
                                   const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PSYGST_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_upper_type1_matches_direct_and_ignores_offsets(void) {
    TEST_SUITE(SCALAPACK_PSYGST_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYGST_LABEL ": upper type1 path matches direct call while offsets, descriptors, and scale are ignored");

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
        SCALAPACK_PSYGST_REAL_TYPE scale = (SCALAPACK_PSYGST_REAL_TYPE)123.0;
        SCALAPACK_PSYGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PSYGST_TYPE direct_a[9] = {
            SCALAPACK_PSYGST_VALUE(2.0, 0.0),  SCALAPACK_PSYGST_VALUE(1.0, -1.0),
            SCALAPACK_PSYGST_VALUE(3.0, 3.0),  SCALAPACK_PSYGST_VALUE(1.0, 1.0),
            SCALAPACK_PSYGST_VALUE(8.0, 0.0),  SCALAPACK_PSYGST_VALUE(2.0, 2.0),
            SCALAPACK_PSYGST_VALUE(3.0, -3.0), SCALAPACK_PSYGST_VALUE(2.0, -2.0),
            SCALAPACK_PSYGST_VALUE(18.0, 0.0),
        };
        SCALAPACK_PSYGST_TYPE wrapper_a[9];
        SCALAPACK_PSYGST_TYPE direct_b[9] = {
            SCALAPACK_PSYGST_VALUE(1.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(0.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(2.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(0.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(3.0, 0.0),
        };
        SCALAPACK_PSYGST_TYPE wrapper_b[9];

        psygst_fill_desc(desca, 100);
        psygst_fill_desc(descb, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PSYGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGST_LABEL " upper info");
        psygst_assert_array_eq(wrapper_a, direct_a, 9, SCALAPACK_PSYGST_LABEL " upper a");
        psygst_assert_array_eq(wrapper_b, direct_b, 9, SCALAPACK_PSYGST_LABEL " upper b");
        SCALAPACK_PSYGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PSYGST_LABEL " upper scale untouched");
    }
}

static void test_lower_type2_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYGST_LABEL ": lower type2 path matches direct call and leaves scale untouched");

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
        SCALAPACK_PSYGST_REAL_TYPE scale = (SCALAPACK_PSYGST_REAL_TYPE)-77.0;
        SCALAPACK_PSYGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PSYGST_TYPE direct_a[9] = {
            SCALAPACK_PSYGST_VALUE(2.0, 0.0),  SCALAPACK_PSYGST_VALUE(1.0, -1.0),
            SCALAPACK_PSYGST_VALUE(3.0, 3.0),  SCALAPACK_PSYGST_VALUE(1.0, 1.0),
            SCALAPACK_PSYGST_VALUE(8.0, 0.0),  SCALAPACK_PSYGST_VALUE(2.0, 2.0),
            SCALAPACK_PSYGST_VALUE(3.0, -3.0), SCALAPACK_PSYGST_VALUE(2.0, -2.0),
            SCALAPACK_PSYGST_VALUE(18.0, 0.0),
        };
        SCALAPACK_PSYGST_TYPE wrapper_a[9];
        SCALAPACK_PSYGST_TYPE direct_b[9] = {
            SCALAPACK_PSYGST_VALUE(1.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(0.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(2.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(0.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(3.0, 0.0),
        };
        SCALAPACK_PSYGST_TYPE wrapper_b[9];

        psygst_fill_desc(desca, 300);
        psygst_fill_desc(descb, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PSYGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGST_LABEL " lower info");
        psygst_assert_array_eq(wrapper_a, direct_a, 9, SCALAPACK_PSYGST_LABEL " lower a");
        psygst_assert_array_eq(wrapper_b, direct_b, 9, SCALAPACK_PSYGST_LABEL " lower b");
        SCALAPACK_PSYGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PSYGST_LABEL " lower scale untouched");
    }
}

static void test_invalid_uplo_matches_direct_and_preserves_scale(void) {
    TEST_CASE(SCALAPACK_PSYGST_LABEL ": invalid uplo matches direct error path and preserves scale");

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
        SCALAPACK_PSYGST_REAL_TYPE scale = (SCALAPACK_PSYGST_REAL_TYPE)9.5;
        SCALAPACK_PSYGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PSYGST_TYPE direct_a[4] = {
            SCALAPACK_PSYGST_VALUE(2.0, 0.0), SCALAPACK_PSYGST_VALUE(1.0, -1.0),
            SCALAPACK_PSYGST_VALUE(1.0, 1.0), SCALAPACK_PSYGST_VALUE(3.0, 0.0),
        };
        SCALAPACK_PSYGST_TYPE wrapper_a[4];
        SCALAPACK_PSYGST_TYPE direct_b[4] = {
            SCALAPACK_PSYGST_VALUE(1.0, 0.0), SCALAPACK_PSYGST_VALUE(0.0, 0.0),
            SCALAPACK_PSYGST_VALUE(0.0, 0.0), SCALAPACK_PSYGST_VALUE(2.0, 0.0),
        };
        SCALAPACK_PSYGST_TYPE wrapper_b[4];

        psygst_fill_desc(desca, 500);
        psygst_fill_desc(descb, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PSYGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGST_LABEL " invalid info");
        psygst_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYGST_LABEL " invalid a");
        psygst_assert_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PSYGST_LABEL " invalid b");
        SCALAPACK_PSYGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PSYGST_LABEL " invalid scale untouched");
    }
}

static void test_zero_n_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYGST_LABEL ": n=0 quick return matches direct call and preserves scale");

    {
        int itype = 1;
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int info_direct = 123;
        int info_wrapper = 123;
        int ia = 65;
        int ja = 70;
        int ib = 75;
        int jb = 80;
        int desca[9];
        int descb[9];
        SCALAPACK_PSYGST_REAL_TYPE scale = (SCALAPACK_PSYGST_REAL_TYPE)314.0;
        SCALAPACK_PSYGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PSYGST_TYPE direct_a[1] = {SCALAPACK_PSYGST_VALUE(4.0, 0.0)};
        SCALAPACK_PSYGST_TYPE wrapper_a[1];
        SCALAPACK_PSYGST_TYPE direct_b[1] = {SCALAPACK_PSYGST_VALUE(2.0, 0.0)};
        SCALAPACK_PSYGST_TYPE wrapper_b[1];

        psygst_fill_desc(desca, 700);
        psygst_fill_desc(descb, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PSYGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGST_LABEL " n-zero info");
        psygst_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYGST_LABEL " n-zero a");
        psygst_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PSYGST_LABEL " n-zero b");
        SCALAPACK_PSYGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PSYGST_LABEL " n-zero scale untouched");
    }
}

static void test_singleton_type3_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYGST_LABEL ": singleton type3 path matches direct call and leaves scale untouched");

    {
        int itype = 3;
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int info_direct = -1;
        int info_wrapper = -1;
        int ia = 85;
        int ja = 90;
        int ib = 95;
        int jb = 100;
        int desca[9];
        int descb[9];
        SCALAPACK_PSYGST_REAL_TYPE scale = (SCALAPACK_PSYGST_REAL_TYPE)271.0;
        SCALAPACK_PSYGST_REAL_TYPE initial_scale = scale;
        SCALAPACK_PSYGST_TYPE direct_a[1] = {SCALAPACK_PSYGST_VALUE(4.0, 0.0)};
        SCALAPACK_PSYGST_TYPE wrapper_a[1];
        SCALAPACK_PSYGST_TYPE direct_b[1] = {SCALAPACK_PSYGST_VALUE(2.0, 0.0)};
        SCALAPACK_PSYGST_TYPE wrapper_b[1];

        psygst_fill_desc(desca, 900);
        psygst_fill_desc(descb, 1000);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PSYGST_DIRECT_FN(&itype, &uplo, &n, direct_a, &lda, direct_b, &ldb, &info_direct);
        SCALAPACK_PSYGST_FN(&itype, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb, &scale,
                            &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYGST_LABEL " singleton info");
        psygst_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYGST_LABEL " singleton a");
        psygst_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PSYGST_LABEL " singleton b");
        SCALAPACK_PSYGST_ASSERT_REAL_EQ(scale, initial_scale, SCALAPACK_PSYGST_LABEL " singleton scale untouched");
    }
}

int main(void) {
    srand(42);
    reset_test_stats();
    test_upper_type1_matches_direct_and_ignores_offsets();
    test_lower_type2_matches_direct();
    test_invalid_uplo_matches_direct_and_preserves_scale();
    test_zero_n_quick_return_matches_direct();
    test_singleton_type3_matches_direct();
    print_test_summary(SCALAPACK_PSYGST_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}