#ifndef SCALAPACK_PGEEV_FN
#error SCALAPACK_PGEEV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEV_DIRECT_FN
#error SCALAPACK_PGEEV_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEV_LABEL
#error SCALAPACK_PGEEV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEV_TYPE
#error SCALAPACK_PGEEV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEV_VALUE
#error SCALAPACK_PGEEV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEV_ASSERT_EQ
#error SCALAPACK_PGEEV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static void pgeev_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pgeev_assert_array_eq(const SCALAPACK_PGEEV_TYPE *actual, const SCALAPACK_PGEEV_TYPE *expected, int count,
                                  const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGEEV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_all_vectors_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PGEEV_LABEL " basic");
    TEST_CASE(SCALAPACK_PGEEV_LABEL ": all vectors match direct call while offsets and descriptors are ignored");

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 7;
        int ivl = 9;
        int jvl = 11;
        int ivr = 13;
        int jvr = 15;
        int desca[9];
        int descvl[9];
        int descvr[9];
        SCALAPACK_PGEEV_TYPE direct_a[4] = {
            SCALAPACK_PGEEV_VALUE(2.0, 1.0),
            SCALAPACK_PGEEV_VALUE(0.0, 0.0),
            SCALAPACK_PGEEV_VALUE(1.0, -2.0),
            SCALAPACK_PGEEV_VALUE(-3.0, 4.0),
        };
        SCALAPACK_PGEEV_TYPE wrapper_a[4];
        SCALAPACK_PGEEV_TYPE direct_w[2] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0), SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE wrapper_w[2] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0), SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE direct_vl[4] = {0};
        SCALAPACK_PGEEV_TYPE direct_vr[4] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_vl[4] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_vr[4] = {0};
        SCALAPACK_PGEEV_TYPE direct_work[64] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_work[64] = {0};
        SCALAPACK_PGEEV_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGEEV_REAL_TYPE wrapper_rwork[8] = {0};

        pgeev_fill_desc(desca, 100);
        pgeev_fill_desc(descvl, 200);
        pgeev_fill_desc(descvr, 300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEEV_DIRECT_FN(&jobvl, &jobvr, &n, direct_a, &lda, direct_w, direct_vl, &ldvl, direct_vr, &ldvr,
                                  direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PGEEV_FN(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl, &ivl, &jvl, descvl,
                           wrapper_vr, &ivr, &jvr, descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEV_LABEL " all vectors info");
        pgeev_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGEEV_LABEL " all vectors a");
        pgeev_assert_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PGEEV_LABEL " all vectors w");
        pgeev_assert_array_eq(wrapper_vl, direct_vl, 4, SCALAPACK_PGEEV_LABEL " all vectors vl");
        pgeev_assert_array_eq(wrapper_vr, direct_vr, 4, SCALAPACK_PGEEV_LABEL " all vectors vr");
    }
}

static void test_left_vectors_only_match_direct_and_use_n_sized_ldvl(void) {
    TEST_CASE(SCALAPACK_PGEEV_LABEL ": left vectors only still use n-sized ldvl");

    {
        char jobvl = 'V';
        char jobvr = 'N';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 17;
        int ja = 19;
        int ivl = 23;
        int jvl = 29;
        int ivr = 31;
        int jvr = 37;
        int desca[9];
        int descvl[9];
        int descvr[9];
        SCALAPACK_PGEEV_TYPE direct_a[4] = {
            SCALAPACK_PGEEV_VALUE(1.5, -0.25),
            SCALAPACK_PGEEV_VALUE(4.0, 0.5),
            SCALAPACK_PGEEV_VALUE(-2.0, 3.0),
            SCALAPACK_PGEEV_VALUE(0.25, 1.75),
        };
        SCALAPACK_PGEEV_TYPE wrapper_a[4];
        SCALAPACK_PGEEV_TYPE direct_w[2] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0), SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE wrapper_w[2] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0), SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE direct_vl[4] = {0};
        SCALAPACK_PGEEV_TYPE direct_vr[4] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_vl[4] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_vr[4] = {0};
        SCALAPACK_PGEEV_TYPE direct_work[64] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_work[64] = {0};
        SCALAPACK_PGEEV_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGEEV_REAL_TYPE wrapper_rwork[8] = {0};

        pgeev_fill_desc(desca, 400);
        pgeev_fill_desc(descvl, 500);
        pgeev_fill_desc(descvr, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEEV_DIRECT_FN(&jobvl, &jobvr, &n, direct_a, &lda, direct_w, direct_vl, &ldvl, direct_vr, &ldvr,
                                  direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PGEEV_FN(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl, &ivl, &jvl, descvl,
                           wrapper_vr, &ivr, &jvr, descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEV_LABEL " left vectors info");
        pgeev_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGEEV_LABEL " left vectors a");
        pgeev_assert_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PGEEV_LABEL " left vectors w");
        pgeev_assert_array_eq(wrapper_vl, direct_vl, 4, SCALAPACK_PGEEV_LABEL " left vectors vl");
    }
}

static void test_right_vectors_only_match_direct_and_use_n_sized_ldvr(void) {
    TEST_CASE(SCALAPACK_PGEEV_LABEL ": right vectors only still use n-sized ldvr");

    {
        char jobvl = 'N';
        char jobvr = 'V';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 41;
        int ja = 43;
        int ivl = 47;
        int jvl = 53;
        int ivr = 59;
        int jvr = 61;
        int desca[9];
        int descvl[9];
        int descvr[9];
        SCALAPACK_PGEEV_TYPE direct_a[4] = {
            SCALAPACK_PGEEV_VALUE(-1.0, 2.5),
            SCALAPACK_PGEEV_VALUE(3.0, -1.5),
            SCALAPACK_PGEEV_VALUE(0.5, 4.0),
            SCALAPACK_PGEEV_VALUE(2.0, -0.75),
        };
        SCALAPACK_PGEEV_TYPE wrapper_a[4];
        SCALAPACK_PGEEV_TYPE direct_w[2] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0), SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE wrapper_w[2] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0), SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE direct_vl[4] = {0};
        SCALAPACK_PGEEV_TYPE direct_vr[4] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_vl[4] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_vr[4] = {0};
        SCALAPACK_PGEEV_TYPE direct_work[64] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_work[64] = {0};
        SCALAPACK_PGEEV_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGEEV_REAL_TYPE wrapper_rwork[8] = {0};

        pgeev_fill_desc(desca, 700);
        pgeev_fill_desc(descvl, 800);
        pgeev_fill_desc(descvr, 900);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEEV_DIRECT_FN(&jobvl, &jobvr, &n, direct_a, &lda, direct_w, direct_vl, &ldvl, direct_vr, &ldvr,
                                  direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PGEEV_FN(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl, &ivl, &jvl, descvl,
                           wrapper_vr, &ivr, &jvr, descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEV_LABEL " right vectors info");
        pgeev_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGEEV_LABEL " right vectors a");
        pgeev_assert_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PGEEV_LABEL " right vectors w");
        pgeev_assert_array_eq(wrapper_vr, direct_vr, 4, SCALAPACK_PGEEV_LABEL " right vectors vr");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGEEV_LABEL ": singleton matrix matches direct call");

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 67;
        int ja = 71;
        int ivl = 73;
        int jvl = 79;
        int ivr = 83;
        int jvr = 89;
        int desca[9];
        int descvl[9];
        int descvr[9];
        SCALAPACK_PGEEV_TYPE direct_a[1] = {SCALAPACK_PGEEV_VALUE(-2.5, 3.5)};
        SCALAPACK_PGEEV_TYPE wrapper_a[1];
        SCALAPACK_PGEEV_TYPE direct_w[1] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE wrapper_w[1] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE direct_vl[1] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE direct_vr[1] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE wrapper_vl[1] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE wrapper_vr[1] = {SCALAPACK_PGEEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEV_TYPE direct_work[8] = {0};
        SCALAPACK_PGEEV_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGEEV_REAL_TYPE direct_rwork[2] = {0};
        SCALAPACK_PGEEV_REAL_TYPE wrapper_rwork[2] = {0};

        pgeev_fill_desc(desca, 1000);
        pgeev_fill_desc(descvl, 1100);
        pgeev_fill_desc(descvr, 1200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEEV_DIRECT_FN(&jobvl, &jobvr, &n, direct_a, &lda, direct_w, direct_vl, &ldvl, direct_vr, &ldvr,
                                  direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PGEEV_FN(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl, &ivl, &jvl, descvl,
                           wrapper_vr, &ivr, &jvr, descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEV_LABEL " singleton info");
        pgeev_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEEV_LABEL " singleton a");
        pgeev_assert_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PGEEV_LABEL " singleton w");
        pgeev_assert_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGEEV_LABEL " singleton vl");
        pgeev_assert_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGEEV_LABEL " singleton vr");
    }
}

int main(void) {
    reset_test_stats();
    test_all_vectors_match_direct_and_ignore_offsets();
    test_left_vectors_only_match_direct_and_use_n_sized_ldvl();
    test_right_vectors_only_match_direct_and_use_n_sized_ldvr();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PGEEV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}