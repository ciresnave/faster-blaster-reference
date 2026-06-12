#ifndef SCALAPACK_PGGEV_FN
#error SCALAPACK_PGGEV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEV_DIRECT_FN
#error SCALAPACK_PGGEV_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEV_LABEL
#error SCALAPACK_PGGEV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEV_TYPE
#error SCALAPACK_PGGEV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEV_VALUE
#error SCALAPACK_PGGEV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEV_ASSERT_EQ
#error SCALAPACK_PGGEV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static void pggev_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pggev_assert_array_eq(const SCALAPACK_PGGEV_TYPE *actual, const SCALAPACK_PGGEV_TYPE *expected, int count,
                                  const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGGEV_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_all_vectors_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PGGEV_LABEL " basic");
    TEST_CASE(SCALAPACK_PGGEV_LABEL ": all vectors match direct call while offsets and descriptors are ignored");

    {
        char jobvl = 'V';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 3;
        int ja = 6;
        int ib = 9;
        int jb = 12;
        int ilvl = 15;
        int jvl = 18;
        int ilvr = 21;
        int jvr = 24;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        SCALAPACK_PGGEV_TYPE direct_a[1] = {SCALAPACK_PGGEV_VALUE(6.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_b[1] = {SCALAPACK_PGGEV_VALUE(2.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_a[1];
        SCALAPACK_PGGEV_TYPE wrapper_b[1];
        SCALAPACK_PGGEV_TYPE direct_alpha[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_beta[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_alpha[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_beta[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_vl[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_vr[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_vl[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_vr[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_work[8] = {0};
        SCALAPACK_PGGEV_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGGEV_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGGEV_REAL_TYPE wrapper_rwork[8] = {0};

        pggev_fill_desc(desca, 100);
        pggev_fill_desc(descb, 200);
        pggev_fill_desc(descvl, 300);
        pggev_fill_desc(descvr, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGGEV_DIRECT_FN(&jobvl, &jobvr, &n, direct_a, &lda, direct_b, &ldb, direct_alpha, direct_beta,
                                  direct_vl, &ldvl, direct_vr, &ldvr, direct_work, &lwork, direct_rwork,
                                  &info_direct);
        SCALAPACK_PGGEV_FN(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                           wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr,
                           descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGGEV_LABEL " all vectors info");
        pggev_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGGEV_LABEL " all vectors a");
        pggev_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGGEV_LABEL " all vectors b");
        pggev_assert_array_eq(wrapper_alpha, direct_alpha, 1, SCALAPACK_PGGEV_LABEL " all vectors alpha");
        pggev_assert_array_eq(wrapper_beta, direct_beta, 1, SCALAPACK_PGGEV_LABEL " all vectors beta");
        pggev_assert_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGGEV_LABEL " all vectors vl");
        pggev_assert_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGGEV_LABEL " all vectors vr");
    }
}

static void test_left_vectors_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PGGEV_LABEL ": left vectors only match direct call");

    {
        char jobvl = 'V';
        char jobvr = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 11;
        int ja = 14;
        int ib = 17;
        int jb = 20;
        int ilvl = 23;
        int jvl = 26;
        int ilvr = 29;
        int jvr = 32;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        SCALAPACK_PGGEV_TYPE direct_a[1] = {SCALAPACK_PGGEV_VALUE(-4.0, 1.5)};
        SCALAPACK_PGGEV_TYPE direct_b[1] = {SCALAPACK_PGGEV_VALUE(3.0, -0.5)};
        SCALAPACK_PGGEV_TYPE wrapper_a[1];
        SCALAPACK_PGGEV_TYPE wrapper_b[1];
        SCALAPACK_PGGEV_TYPE direct_alpha[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_beta[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_alpha[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_beta[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_vl[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_vr[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_vl[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_vr[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_work[8] = {0};
        SCALAPACK_PGGEV_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGGEV_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGGEV_REAL_TYPE wrapper_rwork[8] = {0};

        pggev_fill_desc(desca, 500);
        pggev_fill_desc(descb, 600);
        pggev_fill_desc(descvl, 700);
        pggev_fill_desc(descvr, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGGEV_DIRECT_FN(&jobvl, &jobvr, &n, direct_a, &lda, direct_b, &ldb, direct_alpha, direct_beta,
                                  direct_vl, &ldvl, direct_vr, &ldvr, direct_work, &lwork, direct_rwork,
                                  &info_direct);
        SCALAPACK_PGGEV_FN(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                           wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr,
                           descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGGEV_LABEL " left vectors info");
        pggev_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGGEV_LABEL " left vectors a");
        pggev_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGGEV_LABEL " left vectors b");
        pggev_assert_array_eq(wrapper_alpha, direct_alpha, 1, SCALAPACK_PGGEV_LABEL " left vectors alpha");
        pggev_assert_array_eq(wrapper_beta, direct_beta, 1, SCALAPACK_PGGEV_LABEL " left vectors beta");
        pggev_assert_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGGEV_LABEL " left vectors vl");
    }
}

static void test_right_vectors_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PGGEV_LABEL ": right vectors only match direct call");

    {
        char jobvl = 'N';
        char jobvr = 'V';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 35;
        int ja = 38;
        int ib = 41;
        int jb = 44;
        int ilvl = 47;
        int jvl = 50;
        int ilvr = 53;
        int jvr = 56;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        SCALAPACK_PGGEV_TYPE direct_a[1] = {SCALAPACK_PGGEV_VALUE(5.5, -2.0)};
        SCALAPACK_PGGEV_TYPE direct_b[1] = {SCALAPACK_PGGEV_VALUE(1.25, 0.75)};
        SCALAPACK_PGGEV_TYPE wrapper_a[1];
        SCALAPACK_PGGEV_TYPE wrapper_b[1];
        SCALAPACK_PGGEV_TYPE direct_alpha[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_beta[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_alpha[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_beta[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_vl[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_vr[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_vl[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_vr[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_work[8] = {0};
        SCALAPACK_PGGEV_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGGEV_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGGEV_REAL_TYPE wrapper_rwork[8] = {0};

        pggev_fill_desc(desca, 900);
        pggev_fill_desc(descb, 1000);
        pggev_fill_desc(descvl, 1100);
        pggev_fill_desc(descvr, 1200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGGEV_DIRECT_FN(&jobvl, &jobvr, &n, direct_a, &lda, direct_b, &ldb, direct_alpha, direct_beta,
                                  direct_vl, &ldvl, direct_vr, &ldvr, direct_work, &lwork, direct_rwork,
                                  &info_direct);
        SCALAPACK_PGGEV_FN(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                           wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr,
                           descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGGEV_LABEL " right vectors info");
        pggev_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGGEV_LABEL " right vectors a");
        pggev_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGGEV_LABEL " right vectors b");
        pggev_assert_array_eq(wrapper_alpha, direct_alpha, 1, SCALAPACK_PGGEV_LABEL " right vectors alpha");
        pggev_assert_array_eq(wrapper_beta, direct_beta, 1, SCALAPACK_PGGEV_LABEL " right vectors beta");
        pggev_assert_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGGEV_LABEL " right vectors vr");
    }
}

static void test_no_vectors_match_direct(void) {
    TEST_CASE(SCALAPACK_PGGEV_LABEL ": no-vector path matches direct call");

    {
        char jobvl = 'N';
        char jobvr = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 59;
        int ja = 62;
        int ib = 65;
        int jb = 68;
        int ilvl = 71;
        int jvl = 74;
        int ilvr = 77;
        int jvr = 80;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        SCALAPACK_PGGEV_TYPE direct_a[1] = {SCALAPACK_PGGEV_VALUE(8.0, -3.0)};
        SCALAPACK_PGGEV_TYPE direct_b[1] = {SCALAPACK_PGGEV_VALUE(-2.5, 1.0)};
        SCALAPACK_PGGEV_TYPE wrapper_a[1];
        SCALAPACK_PGGEV_TYPE wrapper_b[1];
        SCALAPACK_PGGEV_TYPE direct_alpha[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_beta[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_alpha[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_beta[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_vl[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_vr[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_vl[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE wrapper_vr[1] = {SCALAPACK_PGGEV_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEV_TYPE direct_work[8] = {0};
        SCALAPACK_PGGEV_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGGEV_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGGEV_REAL_TYPE wrapper_rwork[8] = {0};

        pggev_fill_desc(desca, 1300);
        pggev_fill_desc(descb, 1400);
        pggev_fill_desc(descvl, 1500);
        pggev_fill_desc(descvr, 1600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGGEV_DIRECT_FN(&jobvl, &jobvr, &n, direct_a, &lda, direct_b, &ldb, direct_alpha, direct_beta,
                                  direct_vl, &ldvl, direct_vr, &ldvr, direct_work, &lwork, direct_rwork,
                                  &info_direct);
        SCALAPACK_PGGEV_FN(&jobvl, &jobvr, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb, descb,
                           wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr, &ilvr, &jvr,
                           descvr, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGGEV_LABEL " no vectors info");
        pggev_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGGEV_LABEL " no vectors a");
        pggev_assert_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGGEV_LABEL " no vectors b");
        pggev_assert_array_eq(wrapper_alpha, direct_alpha, 1, SCALAPACK_PGGEV_LABEL " no vectors alpha");
        pggev_assert_array_eq(wrapper_beta, direct_beta, 1, SCALAPACK_PGGEV_LABEL " no vectors beta");
        pggev_assert_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGGEV_LABEL " no vectors vl");
        pggev_assert_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGGEV_LABEL " no vectors vr");
    }
}

int main(void) {
    reset_test_stats();
    test_all_vectors_match_direct_and_ignore_offsets();
    test_left_vectors_only_match_direct();
    test_right_vectors_only_match_direct();
    test_no_vectors_match_direct();
    print_test_summary(SCALAPACK_PGGEV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
