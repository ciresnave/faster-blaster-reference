#ifndef SCALAPACK_PGEEVX_REAL_FN
#error SCALAPACK_PGEEVX_REAL_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_REAL_DIRECT_FN
#error SCALAPACK_PGEEVX_REAL_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_REAL_LABEL
#error SCALAPACK_PGEEVX_REAL_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_REAL_TYPE
#error SCALAPACK_PGEEVX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_REAL_VALUE
#error SCALAPACK_PGEEVX_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_REAL_ASSERT_EQ
#error SCALAPACK_PGEEVX_REAL_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pgeevx_real_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pgeevx_real_assert_array_eq(const SCALAPACK_PGEEVX_REAL_TYPE *actual,
                                        const SCALAPACK_PGEEVX_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGEEVX_REAL_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_all_vectors_and_condition_numbers_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PGEEVX_REAL_LABEL " basic");
    TEST_CASE(SCALAPACK_PGEEVX_REAL_LABEL ": all vectors and condition numbers match direct expert driver while offsets and descriptors are ignored");

    {
        char balanc = 'B';
        char jobvl = 'V';
        char jobvr = 'V';
        char sense = 'B';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 64;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int desca[9];
        SCALAPACK_PGEEVX_REAL_TYPE direct_a[4] = {
            SCALAPACK_PGEEVX_REAL_VALUE(2.0),
            SCALAPACK_PGEEVX_REAL_VALUE(0.0),
            SCALAPACK_PGEEVX_REAL_VALUE(0.0),
            SCALAPACK_PGEEVX_REAL_VALUE(5.0),
        };
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_a[4];
        SCALAPACK_PGEEVX_REAL_TYPE direct_wr[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_wr[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_wi[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_wi[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_vl[4] = {0.0, 0.0, 0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_vl[4] = {0.0, 0.0, 0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_vr[4] = {0.0, 0.0, 0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_vr[4] = {0.0, 0.0, 0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_scale[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_scale[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_abnrm = 0.0;
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_abnrm = 0.0;
        SCALAPACK_PGEEVX_REAL_TYPE direct_rconde[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rconde[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_rcondv[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rcondv[2] = {0.0, 0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_work[64] = {0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_work[64] = {0};
        int direct_iwork[4] = {0, 0, 0, 0};
        int wrapper_iwork[4] = {0, 0, 0, 0};

        pgeevx_real_fill_desc(desca, 100);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEEVX_REAL_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_wr, direct_wi,
                                        direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_scale,
                                        &direct_abnrm, direct_rconde, direct_rcondv, direct_work, &lwork,
                                        direct_iwork, &info_direct);
        SCALAPACK_PGEEVX_REAL_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_wr,
                                 wrapper_wi, wrapper_vl, &ldvl, wrapper_vr, &ldvr, &ilo_wrapper, &ihi_wrapper,
                                 wrapper_scale, &wrapper_abnrm, wrapper_rconde, wrapper_rcondv, wrapper_work,
                                 &lwork, wrapper_iwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEVX_REAL_LABEL " all vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGEEVX_REAL_LABEL " all vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGEEVX_REAL_LABEL " all vectors ihi");
        pgeevx_real_assert_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGEEVX_REAL_LABEL " all vectors a");
        pgeevx_real_assert_array_eq(wrapper_wr, direct_wr, 2, SCALAPACK_PGEEVX_REAL_LABEL " all vectors wr");
        pgeevx_real_assert_array_eq(wrapper_wi, direct_wi, 2, SCALAPACK_PGEEVX_REAL_LABEL " all vectors wi");
        pgeevx_real_assert_array_eq(wrapper_vl, direct_vl, 4, SCALAPACK_PGEEVX_REAL_LABEL " all vectors vl");
        pgeevx_real_assert_array_eq(wrapper_vr, direct_vr, 4, SCALAPACK_PGEEVX_REAL_LABEL " all vectors vr");
        pgeevx_real_assert_array_eq(wrapper_scale, direct_scale, 2, SCALAPACK_PGEEVX_REAL_LABEL " all vectors scale");
        pgeevx_real_assert_array_eq(wrapper_rconde, direct_rconde, 2, SCALAPACK_PGEEVX_REAL_LABEL " all vectors rconde");
        pgeevx_real_assert_array_eq(wrapper_rcondv, direct_rcondv, 2, SCALAPACK_PGEEVX_REAL_LABEL " all vectors rcondv");
        SCALAPACK_PGEEVX_REAL_ASSERT_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGEEVX_REAL_LABEL " all vectors abnrm");
    }
}

static void test_left_vectors_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PGEEVX_REAL_LABEL ": left-vectors-only path matches direct expert driver");

    {
        char balanc = 'N';
        char jobvl = 'V';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 41;
        int ja = 44;
        int desca[9];
        SCALAPACK_PGEEVX_REAL_TYPE direct_a[1] = {SCALAPACK_PGEEVX_REAL_VALUE(4.0)};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_a[1] = {SCALAPACK_PGEEVX_REAL_VALUE(4.0)};
        SCALAPACK_PGEEVX_REAL_TYPE direct_wr[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_wr[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_wi[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_wi[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_vl[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_vl[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_vr[1] = {7.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_vr[1] = {7.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_scale[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_scale[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_abnrm = 0.0;
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_abnrm = 0.0;
        SCALAPACK_PGEEVX_REAL_TYPE direct_rconde[1] = {-1.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rconde[1] = {-1.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_rcondv[1] = {-2.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rcondv[1] = {-2.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_work[32] = {0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_work[32] = {0};
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};

        pgeevx_real_fill_desc(desca, 200);

        SCALAPACK_PGEEVX_REAL_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_wr, direct_wi,
                                        direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_scale,
                                        &direct_abnrm, direct_rconde, direct_rcondv, direct_work, &lwork,
                                        direct_iwork, &info_direct);
        SCALAPACK_PGEEVX_REAL_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_wr,
                                 wrapper_wi, wrapper_vl, &ldvl, wrapper_vr, &ldvr, &ilo_wrapper, &ihi_wrapper,
                                 wrapper_scale, &wrapper_abnrm, wrapper_rconde, wrapper_rcondv, wrapper_work,
                                 &lwork, wrapper_iwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEVX_REAL_LABEL " left vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGEEVX_REAL_LABEL " left vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGEEVX_REAL_LABEL " left vectors ihi");
        pgeevx_real_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEEVX_REAL_LABEL " left vectors a");
        pgeevx_real_assert_array_eq(wrapper_wr, direct_wr, 1, SCALAPACK_PGEEVX_REAL_LABEL " left vectors wr");
        pgeevx_real_assert_array_eq(wrapper_wi, direct_wi, 1, SCALAPACK_PGEEVX_REAL_LABEL " left vectors wi");
        pgeevx_real_assert_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGEEVX_REAL_LABEL " left vectors vl");
        pgeevx_real_assert_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGEEVX_REAL_LABEL " left vectors vr");
        pgeevx_real_assert_array_eq(wrapper_scale, direct_scale, 1, SCALAPACK_PGEEVX_REAL_LABEL " left vectors scale");
        pgeevx_real_assert_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGEEVX_REAL_LABEL " left vectors rconde");
        pgeevx_real_assert_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGEEVX_REAL_LABEL " left vectors rcondv");
        SCALAPACK_PGEEVX_REAL_ASSERT_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGEEVX_REAL_LABEL " left vectors abnrm");
    }
}

static void test_right_vectors_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PGEEVX_REAL_LABEL ": right-vectors-only path matches direct expert driver");

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'V';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 61;
        int ja = 64;
        int desca[9];
        SCALAPACK_PGEEVX_REAL_TYPE direct_a[1] = {SCALAPACK_PGEEVX_REAL_VALUE(-2.0)};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_a[1] = {SCALAPACK_PGEEVX_REAL_VALUE(-2.0)};
        SCALAPACK_PGEEVX_REAL_TYPE direct_wr[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_wr[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_wi[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_wi[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_vl[1] = {8.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_vl[1] = {8.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_vr[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_vr[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_scale[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_scale[1] = {0.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_abnrm = 0.0;
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_abnrm = 0.0;
        SCALAPACK_PGEEVX_REAL_TYPE direct_rconde[1] = {-3.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rconde[1] = {-3.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_rcondv[1] = {-4.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rcondv[1] = {-4.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_work[32] = {0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_work[32] = {0};
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};

        pgeevx_real_fill_desc(desca, 300);

        SCALAPACK_PGEEVX_REAL_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_wr, direct_wi,
                                        direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_scale,
                                        &direct_abnrm, direct_rconde, direct_rcondv, direct_work, &lwork,
                                        direct_iwork, &info_direct);
        SCALAPACK_PGEEVX_REAL_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_wr,
                                 wrapper_wi, wrapper_vl, &ldvl, wrapper_vr, &ldvr, &ilo_wrapper, &ihi_wrapper,
                                 wrapper_scale, &wrapper_abnrm, wrapper_rconde, wrapper_rcondv, wrapper_work,
                                 &lwork, wrapper_iwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEVX_REAL_LABEL " right vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGEEVX_REAL_LABEL " right vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGEEVX_REAL_LABEL " right vectors ihi");
        pgeevx_real_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEEVX_REAL_LABEL " right vectors a");
        pgeevx_real_assert_array_eq(wrapper_wr, direct_wr, 1, SCALAPACK_PGEEVX_REAL_LABEL " right vectors wr");
        pgeevx_real_assert_array_eq(wrapper_wi, direct_wi, 1, SCALAPACK_PGEEVX_REAL_LABEL " right vectors wi");
        pgeevx_real_assert_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGEEVX_REAL_LABEL " right vectors vl");
        pgeevx_real_assert_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGEEVX_REAL_LABEL " right vectors vr");
        pgeevx_real_assert_array_eq(wrapper_scale, direct_scale, 1, SCALAPACK_PGEEVX_REAL_LABEL " right vectors scale");
        pgeevx_real_assert_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGEEVX_REAL_LABEL " right vectors rconde");
        pgeevx_real_assert_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGEEVX_REAL_LABEL " right vectors rcondv");
        SCALAPACK_PGEEVX_REAL_ASSERT_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGEEVX_REAL_LABEL " right vectors abnrm");
    }
}

static void test_zero_n_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PGEEVX_REAL_LABEL ": n=0 quick return matches direct expert driver");

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        int n = 0;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 1;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = -1;
        int ihi_direct = -1;
        int ilo_wrapper = -1;
        int ihi_wrapper = -1;
        int ia = 81;
        int ja = 84;
        int desca[9];
        SCALAPACK_PGEEVX_REAL_TYPE direct_a[1] = {SCALAPACK_PGEEVX_REAL_VALUE(1.0)};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_a[1] = {SCALAPACK_PGEEVX_REAL_VALUE(1.0)};
        SCALAPACK_PGEEVX_REAL_TYPE direct_wr[1] = {-1.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_wr[1] = {-1.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_wi[1] = {-2.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_wi[1] = {-2.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_vl[1] = {-3.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_vl[1] = {-3.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_vr[1] = {-4.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_vr[1] = {-4.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_scale[1] = {-5.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_scale[1] = {-5.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_abnrm = -6.0;
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_abnrm = -6.0;
        SCALAPACK_PGEEVX_REAL_TYPE direct_rconde[1] = {-7.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rconde[1] = {-7.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_rcondv[1] = {-8.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rcondv[1] = {-8.0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_work[1] = {-9.0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_work[1] = {-9.0};
        int direct_iwork[1] = {-10};
        int wrapper_iwork[1] = {-10};

        pgeevx_real_fill_desc(desca, 400);

        SCALAPACK_PGEEVX_REAL_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_wr, direct_wi,
                                        direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_scale,
                                        &direct_abnrm, direct_rconde, direct_rcondv, direct_work, &lwork,
                                        direct_iwork, &info_direct);
        SCALAPACK_PGEEVX_REAL_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_wr,
                                 wrapper_wi, wrapper_vl, &ldvl, wrapper_vr, &ldvr, &ilo_wrapper, &ihi_wrapper,
                                 wrapper_scale, &wrapper_abnrm, wrapper_rconde, wrapper_rcondv, wrapper_work,
                                 &lwork, wrapper_iwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEVX_REAL_LABEL " n-zero info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGEEVX_REAL_LABEL " n-zero ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGEEVX_REAL_LABEL " n-zero ihi");
        pgeevx_real_assert_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero a");
        pgeevx_real_assert_array_eq(wrapper_wr, direct_wr, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero wr");
        pgeevx_real_assert_array_eq(wrapper_wi, direct_wi, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero wi");
        pgeevx_real_assert_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero vl");
        pgeevx_real_assert_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero vr");
        pgeevx_real_assert_array_eq(wrapper_scale, direct_scale, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero scale");
        pgeevx_real_assert_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero rconde");
        pgeevx_real_assert_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero rcondv");
        pgeevx_real_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PGEEVX_REAL_LABEL " n-zero work");
        SCALAPACK_PGEEVX_REAL_ASSERT_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGEEVX_REAL_LABEL " n-zero abnrm");
    }
}

int main(void) {
    reset_test_stats();
    test_all_vectors_and_condition_numbers_match_direct_and_ignore_offsets();
    test_left_vectors_only_match_direct();
    test_right_vectors_only_match_direct();
    test_zero_n_quick_return_matches_direct();
    print_test_summary(SCALAPACK_PGEEVX_REAL_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}