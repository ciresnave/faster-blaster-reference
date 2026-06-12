#ifndef SCALAPACK_PGGEVX_FN
#error SCALAPACK_PGGEVX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEVX_DIRECT_FN
#error SCALAPACK_PGGEVX_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEVX_LABEL
#error SCALAPACK_PGGEVX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEVX_TYPE
#error SCALAPACK_PGGEVX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEVX_VALUE
#error SCALAPACK_PGGEVX_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEVX_REAL_TYPE
#error SCALAPACK_PGGEVX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEVX_ASSERT_EQ
#error SCALAPACK_PGGEVX_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGGEVX_ASSERT_REAL_EQ
#error SCALAPACK_PGGEVX_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static void pggevx_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pggevx_assert_complex_array_eq(const SCALAPACK_PGGEVX_TYPE *actual, const SCALAPACK_PGGEVX_TYPE *expected,
                                           int count, const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGGEVX_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void pggevx_assert_real_array_eq(const SCALAPACK_PGGEVX_REAL_TYPE *actual,
                                        const SCALAPACK_PGGEVX_REAL_TYPE *expected, int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_all_vectors_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PGGEVX_LABEL " basic");
    TEST_CASE(SCALAPACK_PGGEVX_LABEL ": all vectors match direct expert driver while offsets and descriptors are ignored");

    {
        char balanc = 'N';
        char jobvl = 'V';
        char jobvr = 'V';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int ilvl = 25;
        int jvl = 30;
        int ilvr = 35;
        int jvr = 40;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        int direct_bwork[1] = {0};
        int wrapper_bwork[1] = {0};
        SCALAPACK_PGGEVX_TYPE direct_a[1] = {SCALAPACK_PGGEVX_VALUE(6.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_b[1] = {SCALAPACK_PGGEVX_VALUE(2.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_a[1];
        SCALAPACK_PGGEVX_TYPE wrapper_b[1];
        SCALAPACK_PGGEVX_TYPE direct_alpha[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_beta[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_alpha[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_beta[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_vl[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_vr[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_vl[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_vr[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_REAL_TYPE direct_lscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_lscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rconde[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rcondv[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rconde[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rcondv[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_abnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE direct_bbnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_abnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_bbnrm = 0;
        SCALAPACK_PGGEVX_TYPE direct_work[8] = {0};
        SCALAPACK_PGGEVX_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rwork[8] = {0};

        pggevx_fill_desc(desca, 100);
        pggevx_fill_desc(descb, 200);
        pggevx_fill_desc(descvl, 300);
        pggevx_fill_desc(descvr, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGGEVX_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_b, &ldb,
                                   direct_alpha, direct_beta, direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct,
                                   &ihi_direct, direct_lscale, direct_rscale, &direct_abnrm, &direct_bbnrm,
                                   direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork, direct_iwork,
                                   direct_bwork, &info_direct);
        SCALAPACK_PGGEVX_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                            descb, wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr,
                            &ilvr, &jvr, descvr, &ilo_wrapper, &ihi_wrapper, wrapper_lscale, wrapper_rscale,
                            &wrapper_abnrm, &wrapper_bbnrm, wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork,
                            wrapper_rwork, wrapper_iwork, wrapper_bwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGGEVX_LABEL " all vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGGEVX_LABEL " all vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGGEVX_LABEL " all vectors ihi");
        pggevx_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGGEVX_LABEL " all vectors a");
        pggevx_assert_complex_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGGEVX_LABEL " all vectors b");
        pggevx_assert_complex_array_eq(wrapper_alpha, direct_alpha, 1, SCALAPACK_PGGEVX_LABEL " all vectors alpha");
        pggevx_assert_complex_array_eq(wrapper_beta, direct_beta, 1, SCALAPACK_PGGEVX_LABEL " all vectors beta");
        pggevx_assert_complex_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGGEVX_LABEL " all vectors vl");
        pggevx_assert_complex_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGGEVX_LABEL " all vectors vr");
        pggevx_assert_real_array_eq(wrapper_lscale, direct_lscale, 1, SCALAPACK_PGGEVX_LABEL " all vectors lscale");
        pggevx_assert_real_array_eq(wrapper_rscale, direct_rscale, 1, SCALAPACK_PGGEVX_LABEL " all vectors rscale");
        pggevx_assert_real_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGGEVX_LABEL " all vectors rconde");
        pggevx_assert_real_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGGEVX_LABEL " all vectors rcondv");
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGGEVX_LABEL " all vectors abnrm");
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(wrapper_bbnrm, direct_bbnrm, SCALAPACK_PGGEVX_LABEL " all vectors bbnrm");
    }
}

static void test_left_vectors_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PGGEVX_LABEL ": left-vectors-only path matches direct expert driver");

    {
        char balanc = 'N';
        char jobvl = 'V';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 41;
        int ja = 44;
        int ib = 47;
        int jb = 50;
        int ilvl = 53;
        int jvl = 56;
        int ilvr = 59;
        int jvr = 62;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        int direct_bwork[1] = {0};
        int wrapper_bwork[1] = {0};
        SCALAPACK_PGGEVX_TYPE direct_a[1] = {SCALAPACK_PGGEVX_VALUE(4.0, -1.0)};
        SCALAPACK_PGGEVX_TYPE direct_b[1] = {SCALAPACK_PGGEVX_VALUE(3.0, 0.5)};
        SCALAPACK_PGGEVX_TYPE wrapper_a[1];
        SCALAPACK_PGGEVX_TYPE wrapper_b[1];
        SCALAPACK_PGGEVX_TYPE direct_alpha[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_beta[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_alpha[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_beta[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_vl[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_vr[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_vl[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_vr[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_REAL_TYPE direct_lscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_lscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rconde[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rcondv[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rconde[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rcondv[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_abnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE direct_bbnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_abnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_bbnrm = 0;
        SCALAPACK_PGGEVX_TYPE direct_work[8] = {0};
        SCALAPACK_PGGEVX_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rwork[8] = {0};

        pggevx_fill_desc(desca, 500);
        pggevx_fill_desc(descb, 600);
        pggevx_fill_desc(descvl, 700);
        pggevx_fill_desc(descvr, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGGEVX_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_b, &ldb,
                                   direct_alpha, direct_beta, direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct,
                                   &ihi_direct, direct_lscale, direct_rscale, &direct_abnrm, &direct_bbnrm,
                                   direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork, direct_iwork,
                                   direct_bwork, &info_direct);
        SCALAPACK_PGGEVX_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                            descb, wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr,
                            &ilvr, &jvr, descvr, &ilo_wrapper, &ihi_wrapper, wrapper_lscale, wrapper_rscale,
                            &wrapper_abnrm, &wrapper_bbnrm, wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork,
                            wrapper_rwork, wrapper_iwork, wrapper_bwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGGEVX_LABEL " left vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGGEVX_LABEL " left vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGGEVX_LABEL " left vectors ihi");
        pggevx_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGGEVX_LABEL " left vectors a");
        pggevx_assert_complex_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGGEVX_LABEL " left vectors b");
        pggevx_assert_complex_array_eq(wrapper_alpha, direct_alpha, 1, SCALAPACK_PGGEVX_LABEL " left vectors alpha");
        pggevx_assert_complex_array_eq(wrapper_beta, direct_beta, 1, SCALAPACK_PGGEVX_LABEL " left vectors beta");
        pggevx_assert_complex_array_eq(wrapper_vl, direct_vl, 1, SCALAPACK_PGGEVX_LABEL " left vectors vl");
        pggevx_assert_real_array_eq(wrapper_lscale, direct_lscale, 1, SCALAPACK_PGGEVX_LABEL " left vectors lscale");
        pggevx_assert_real_array_eq(wrapper_rscale, direct_rscale, 1, SCALAPACK_PGGEVX_LABEL " left vectors rscale");
        pggevx_assert_real_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGGEVX_LABEL " left vectors rconde");
        pggevx_assert_real_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGGEVX_LABEL " left vectors rcondv");
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGGEVX_LABEL " left vectors abnrm");
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(wrapper_bbnrm, direct_bbnrm, SCALAPACK_PGGEVX_LABEL " left vectors bbnrm");
    }
}

static void test_right_vectors_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PGGEVX_LABEL ": right-vectors-only path matches direct expert driver");

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'V';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 65;
        int ja = 68;
        int ib = 71;
        int jb = 74;
        int ilvl = 77;
        int jvl = 80;
        int ilvr = 83;
        int jvr = 86;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        int direct_bwork[1] = {0};
        int wrapper_bwork[1] = {0};
        SCALAPACK_PGGEVX_TYPE direct_a[1] = {SCALAPACK_PGGEVX_VALUE(-5.0, 2.0)};
        SCALAPACK_PGGEVX_TYPE direct_b[1] = {SCALAPACK_PGGEVX_VALUE(1.5, -0.5)};
        SCALAPACK_PGGEVX_TYPE wrapper_a[1];
        SCALAPACK_PGGEVX_TYPE wrapper_b[1];
        SCALAPACK_PGGEVX_TYPE direct_alpha[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_beta[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_alpha[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_beta[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_vl[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_vr[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_vl[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_vr[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_REAL_TYPE direct_lscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_lscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rconde[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rcondv[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rconde[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rcondv[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_abnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE direct_bbnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_abnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_bbnrm = 0;
        SCALAPACK_PGGEVX_TYPE direct_work[8] = {0};
        SCALAPACK_PGGEVX_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rwork[8] = {0};

        pggevx_fill_desc(desca, 900);
        pggevx_fill_desc(descb, 1000);
        pggevx_fill_desc(descvl, 1100);
        pggevx_fill_desc(descvr, 1200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGGEVX_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_b, &ldb,
                                   direct_alpha, direct_beta, direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct,
                                   &ihi_direct, direct_lscale, direct_rscale, &direct_abnrm, &direct_bbnrm,
                                   direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork, direct_iwork,
                                   direct_bwork, &info_direct);
        SCALAPACK_PGGEVX_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                            descb, wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr,
                            &ilvr, &jvr, descvr, &ilo_wrapper, &ihi_wrapper, wrapper_lscale, wrapper_rscale,
                            &wrapper_abnrm, &wrapper_bbnrm, wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork,
                            wrapper_rwork, wrapper_iwork, wrapper_bwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGGEVX_LABEL " right vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGGEVX_LABEL " right vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGGEVX_LABEL " right vectors ihi");
        pggevx_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGGEVX_LABEL " right vectors a");
        pggevx_assert_complex_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGGEVX_LABEL " right vectors b");
        pggevx_assert_complex_array_eq(wrapper_alpha, direct_alpha, 1, SCALAPACK_PGGEVX_LABEL " right vectors alpha");
        pggevx_assert_complex_array_eq(wrapper_beta, direct_beta, 1, SCALAPACK_PGGEVX_LABEL " right vectors beta");
        pggevx_assert_complex_array_eq(wrapper_vr, direct_vr, 1, SCALAPACK_PGGEVX_LABEL " right vectors vr");
        pggevx_assert_real_array_eq(wrapper_lscale, direct_lscale, 1, SCALAPACK_PGGEVX_LABEL " right vectors lscale");
        pggevx_assert_real_array_eq(wrapper_rscale, direct_rscale, 1, SCALAPACK_PGGEVX_LABEL " right vectors rscale");
        pggevx_assert_real_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGGEVX_LABEL " right vectors rconde");
        pggevx_assert_real_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGGEVX_LABEL " right vectors rcondv");
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGGEVX_LABEL " right vectors abnrm");
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(wrapper_bbnrm, direct_bbnrm, SCALAPACK_PGGEVX_LABEL " right vectors bbnrm");
    }
}

static void test_no_vectors_match_direct(void) {
    TEST_CASE(SCALAPACK_PGGEVX_LABEL ": no-vector path matches direct expert driver");

    {
        char balanc = 'N';
        char jobvl = 'N';
        char jobvr = 'N';
        char sense = 'N';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldvl = 1;
        int ldvr = 1;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ilo_direct = 0;
        int ihi_direct = 0;
        int ilo_wrapper = 0;
        int ihi_wrapper = 0;
        int ia = 125;
        int ja = 130;
        int ib = 135;
        int jb = 140;
        int ilvl = 145;
        int jvl = 150;
        int ilvr = 155;
        int jvr = 160;
        int desca[9];
        int descb[9];
        int descvl[9];
        int descvr[9];
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        int direct_bwork[1] = {0};
        int wrapper_bwork[1] = {0};
        SCALAPACK_PGGEVX_TYPE direct_a[1] = {SCALAPACK_PGGEVX_VALUE(7.0, -2.0)};
        SCALAPACK_PGGEVX_TYPE direct_b[1] = {SCALAPACK_PGGEVX_VALUE(-1.5, 0.25)};
        SCALAPACK_PGGEVX_TYPE wrapper_a[1];
        SCALAPACK_PGGEVX_TYPE wrapper_b[1];
        SCALAPACK_PGGEVX_TYPE direct_alpha[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_beta[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_alpha[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_beta[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_vl[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE direct_vr[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_vl[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_TYPE wrapper_vr[1] = {SCALAPACK_PGGEVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGGEVX_REAL_TYPE direct_lscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_lscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rscale[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rconde[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rcondv[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rconde[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rcondv[1] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_abnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE direct_bbnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_abnrm = 0;
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_bbnrm = 0;
        SCALAPACK_PGGEVX_TYPE direct_work[8] = {0};
        SCALAPACK_PGGEVX_TYPE wrapper_work[8] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE direct_rwork[8] = {0};
        SCALAPACK_PGGEVX_REAL_TYPE wrapper_rwork[8] = {0};

        pggevx_fill_desc(desca, 1300);
        pggevx_fill_desc(descb, 1400);
        pggevx_fill_desc(descvl, 1500);
        pggevx_fill_desc(descvr, 1600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));

        SCALAPACK_PGGEVX_DIRECT_FN(&balanc, &jobvl, &jobvr, &sense, &n, direct_a, &lda, direct_b, &ldb,
                                   direct_alpha, direct_beta, direct_vl, &ldvl, direct_vr, &ldvr, &ilo_direct,
                                   &ihi_direct, direct_lscale, direct_rscale, &direct_abnrm, &direct_bbnrm,
                                   direct_rconde, direct_rcondv, direct_work, &lwork, direct_rwork, direct_iwork,
                                   direct_bwork, &info_direct);
        SCALAPACK_PGGEVX_FN(&balanc, &jobvl, &jobvr, &sense, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                            descb, wrapper_alpha, wrapper_beta, wrapper_vl, &ilvl, &jvl, descvl, wrapper_vr,
                            &ilvr, &jvr, descvr, &ilo_wrapper, &ihi_wrapper, wrapper_lscale, wrapper_rscale,
                            &wrapper_abnrm, &wrapper_bbnrm, wrapper_rconde, wrapper_rcondv, wrapper_work, &lwork,
                            wrapper_rwork, wrapper_iwork, wrapper_bwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PGGEVX_LABEL " no vectors info");
        ASSERT_EQ_INT(ilo_wrapper, ilo_direct, SCALAPACK_PGGEVX_LABEL " no vectors ilo");
        ASSERT_EQ_INT(ihi_wrapper, ihi_direct, SCALAPACK_PGGEVX_LABEL " no vectors ihi");
        pggevx_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PGGEVX_LABEL " no vectors a");
        pggevx_assert_complex_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PGGEVX_LABEL " no vectors b");
        pggevx_assert_complex_array_eq(wrapper_alpha, direct_alpha, 1, SCALAPACK_PGGEVX_LABEL " no vectors alpha");
        pggevx_assert_complex_array_eq(wrapper_beta, direct_beta, 1, SCALAPACK_PGGEVX_LABEL " no vectors beta");
        pggevx_assert_real_array_eq(wrapper_lscale, direct_lscale, 1, SCALAPACK_PGGEVX_LABEL " no vectors lscale");
        pggevx_assert_real_array_eq(wrapper_rscale, direct_rscale, 1, SCALAPACK_PGGEVX_LABEL " no vectors rscale");
        pggevx_assert_real_array_eq(wrapper_rconde, direct_rconde, 1, SCALAPACK_PGGEVX_LABEL " no vectors rconde");
        pggevx_assert_real_array_eq(wrapper_rcondv, direct_rcondv, 1, SCALAPACK_PGGEVX_LABEL " no vectors rcondv");
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(wrapper_abnrm, direct_abnrm, SCALAPACK_PGGEVX_LABEL " no vectors abnrm");
        SCALAPACK_PGGEVX_ASSERT_REAL_EQ(wrapper_bbnrm, direct_bbnrm, SCALAPACK_PGGEVX_LABEL " no vectors bbnrm");
    }
}

int main(void) {
    reset_test_stats();
    test_all_vectors_match_direct_and_ignore_offsets();
    test_left_vectors_only_match_direct();
    test_right_vectors_only_match_direct();
    test_no_vectors_match_direct();
    print_test_summary(SCALAPACK_PGGEVX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
