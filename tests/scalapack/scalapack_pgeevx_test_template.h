#ifndef SCALAPACK_PGEEVX_FN
#error SCALAPACK_PGEEVX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_DIRECT_FN
#error SCALAPACK_PGEEVX_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_LABEL
#error SCALAPACK_PGEEVX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_TYPE
#error SCALAPACK_PGEEVX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_REAL_TYPE
#error SCALAPACK_PGEEVX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_VALUE
#error SCALAPACK_PGEEVX_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_ASSERT_EQ
#error SCALAPACK_PGEEVX_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGEEVX_ASSERT_REAL_EQ
#error SCALAPACK_PGEEVX_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pgeevx_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pgeevx_assert_complex_array_eq(const SCALAPACK_PGEEVX_TYPE *actual,
                                           const SCALAPACK_PGEEVX_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGEEVX_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void pgeevx_assert_real_array_eq(const SCALAPACK_PGEEVX_REAL_TYPE *actual,
                                        const SCALAPACK_PGEEVX_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGEEVX_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_all_vectors_and_condition_numbers_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PGEEVX_LABEL " basic");
    TEST_CASE(SCALAPACK_PGEEVX_LABEL ": all vectors and condition numbers match direct expert driver while offsets and descriptors are ignored");

    {
        char balanc = 'B';
        char jobvl = 'V';
        char jobvr = 'V';
        char sense = 'B';
        int n = 2;
        int lda = 2;
        int ldvl = 2;
        int ldvr = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int desca[9];
        SCALAPACK_PGEEVX_TYPE direct_a[4] = {
            SCALAPACK_PGEEVX_VALUE(2.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(5.0, 0.0),
        };
        SCALAPACK_PGEEVX_TYPE wrapper_a[4];
        SCALAPACK_PGEEVX_TYPE direct_w[2] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_w[2] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE direct_vl[4] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_TYPE wrapper_vl[4] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_TYPE direct_vr[4] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_TYPE wrapper_vr[4] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_REAL_TYPE direct_scale[2] = {0, 0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_scale[2] = {0, 0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_abnrm = 0;
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_abnrm = 0;
        SCALAPACK_PGEEVX_REAL_TYPE direct_rconde[2] = {0, 0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rconde[2] = {0, 0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_rcondv[2] = {0, 0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rcondv[2] = {0, 0};
        SCALAPACK_PGEEVX_TYPE direct_work[8] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_TYPE wrapper_work[8] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_REAL_TYPE direct_rwork[4] = {0, 0, 0, 0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rwork[4] = {0, 0, 0, 0};

        pgeevx_fill_desc(desca, 100);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEEVX_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_w, direct_vl, &ldvl,
                                   direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_scale, &direct_abnrm,
                                   direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PGEEVX_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl,
                            &ldvl, wrapper_vr, &ldvr, &ilo_wrapper, &ihi_wrapper, wrapper_scale, &wrapper_abnrm,
                            wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEVX_LABEL " all vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGEEVX_LABEL " all vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGEEVX_LABEL " all vectors ihi");
        pgeevx_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PGEEVX_LABEL " all vectors a");
        pgeevx_assert_complex_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PGEEVX_LABEL " all vectors w");
        pgeevx_assert_complex_array_eq(wrapper_vl, direct_vl, 4, SCALAPACK_PGEEVX_LABEL " all vectors vl");
        pgeevx_assert_complex_array_eq(wrapper_vr, direct_vr, 4, SCALAPACK_PGEEVX_LABEL " all vectors vr");
        pgeevx_assert_real_array_eq(wrapper_scale, direct_scale, 2, SCALAPACK_PGEEVX_LABEL " all vectors scale");
        pgeevx_assert_real_array_eq(wrapper_rconde, direct_rconde, 2, SCALAPACK_PGEEVX_LABEL " all vectors rconde");
        pgeevx_assert_real_array_eq(wrapper_rcondv, direct_rcondv, 2, SCALAPACK_PGEEVX_LABEL " all vectors rcondv");
        SCALAPACK_PGEEVX_ASSERT_REAL_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGEEVX_LABEL " all vectors abnrm");
    }
}

static void test_left_vectors_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PGEEVX_LABEL ": left-vectors-only path matches direct expert driver");

    {
        char balanc = 'N';
        char jobvl = 'V';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 4;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 41;
        int ja = 44;
        int desca[9];
        SCALAPACK_PGEEVX_TYPE direct_a[1] = {SCALAPACK_PGEEVX_VALUE(4.0, -1.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_a[1];
        SCALAPACK_PGEEVX_TYPE direct_w[1] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_w[1] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE direct_vl[1] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_vl[1] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE direct_vr[1] = {SCALAPACK_PGEEVX_VALUE(7.0, 2.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_vr[1] = {SCALAPACK_PGEEVX_VALUE(7.0, 2.0)};
        SCALAPACK_PGEEVX_REAL_TYPE direct_scale[1] = {0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_scale[1] = {0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_abnrm = 0;
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_abnrm = 0;
        SCALAPACK_PGEEVX_REAL_TYPE direct_rconde[1] = {-1};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rconde[1] = {-1};
        SCALAPACK_PGEEVX_REAL_TYPE direct_rcondv[1] = {-2};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rcondv[1] = {-2};
        SCALAPACK_PGEEVX_TYPE direct_work[4] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_TYPE wrapper_work[4] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_REAL_TYPE direct_rwork[2] = {0, 0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rwork[2] = {0, 0};

        pgeevx_fill_desc(desca, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEEVX_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_w, direct_vl, &ldvl,
                                   direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_scale, &direct_abnrm,
                                   direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PGEEVX_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl,
                            &ldvl, wrapper_vr, &ldvr, &ilo_wrapper, &ihi_wrapper, wrapper_scale, &wrapper_abnrm,
                            wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEVX_LABEL " left vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGEEVX_LABEL " left vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGEEVX_LABEL " left vectors ihi");
        pgeevx_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEEVX_LABEL " left vectors a");
        pgeevx_assert_complex_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PGEEVX_LABEL " left vectors w");
        pgeevx_assert_complex_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGEEVX_LABEL " left vectors vl");
        pgeevx_assert_complex_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGEEVX_LABEL " left vectors vr");
        pgeevx_assert_real_array_eq(wrapper_scale, direct_scale, 1, SCALAPACK_PGEEVX_LABEL " left vectors scale");
        pgeevx_assert_real_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGEEVX_LABEL " left vectors rconde");
        pgeevx_assert_real_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGEEVX_LABEL " left vectors rcondv");
        SCALAPACK_PGEEVX_ASSERT_REAL_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGEEVX_LABEL " left vectors abnrm");
    }
}

static void test_right_vectors_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PGEEVX_LABEL ": right-vectors-only path matches direct expert driver");

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'V';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 4;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 61;
        int ja = 64;
        int desca[9];
        SCALAPACK_PGEEVX_TYPE direct_a[1] = {SCALAPACK_PGEEVX_VALUE(-2.0, 3.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_a[1];
        SCALAPACK_PGEEVX_TYPE direct_w[1] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_w[1] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE direct_vl[1] = {SCALAPACK_PGEEVX_VALUE(8.0, -4.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_vl[1] = {SCALAPACK_PGEEVX_VALUE(8.0, -4.0)};
        SCALAPACK_PGEEVX_TYPE direct_vr[1] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_TYPE wrapper_vr[1] = {SCALAPACK_PGEEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGEEVX_REAL_TYPE direct_scale[1] = {0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_scale[1] = {0};
        SCALAPACK_PGEEVX_REAL_TYPE direct_abnrm = 0;
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_abnrm = 0;
        SCALAPACK_PGEEVX_REAL_TYPE direct_rconde[1] = {-3};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rconde[1] = {-3};
        SCALAPACK_PGEEVX_REAL_TYPE direct_rcondv[1] = {-4};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rcondv[1] = {-4};
        SCALAPACK_PGEEVX_TYPE direct_work[4] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_TYPE wrapper_work[4] = {
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
            SCALAPACK_PGEEVX_VALUE(0.0, 0.0), SCALAPACK_PGEEVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PGEEVX_REAL_TYPE direct_rwork[2] = {0, 0};
        SCALAPACK_PGEEVX_REAL_TYPE wrapper_rwork[2] = {0, 0};

        pgeevx_fill_desc(desca, 300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PGEEVX_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_w, direct_vl, &ldvl,
                                   direct_vr, &ldvr, &ilo_direct, &ihi_direct, direct_scale, &direct_abnrm,
                                   direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork, &info_direct);
        SCALAPACK_PGEEVX_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_vl,
                            &ldvl, wrapper_vr, &ldvr, &ilo_wrapper, &ihi_wrapper, wrapper_scale, &wrapper_abnrm,
                            wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork, wrapper_rwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGEEVX_LABEL " right vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGEEVX_LABEL " right vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGEEVX_LABEL " right vectors ihi");
        pgeevx_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGEEVX_LABEL " right vectors a");
        pgeevx_assert_complex_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PGEEVX_LABEL " right vectors w");
        pgeevx_assert_complex_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGEEVX_LABEL " right vectors vl");
        pgeevx_assert_complex_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGEEVX_LABEL " right vectors vr");
        pgeevx_assert_real_array_eq(wrapper_scale, direct_scale, 1, SCALAPACK_PGEEVX_LABEL " right vectors scale");
        pgeevx_assert_real_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGEEVX_LABEL " right vectors rconde");
        pgeevx_assert_real_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGEEVX_LABEL " right vectors rcondv");
        SCALAPACK_PGEEVX_ASSERT_REAL_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGEEVX_LABEL " right vectors abnrm");
    }
}

int main(void) {
    reset_test_stats();
    test_all_vectors_and_condition_numbers_match_direct_and_ignore_offsets();
    test_left_vectors_only_match_direct();
    test_right_vectors_only_match_direct();
    print_test_summary(SCALAPACK_PGEEVX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
