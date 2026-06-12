#ifndef SCALAPACK_PHEGVX_FN
#error SCALAPACK_PHEGVX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVX_DIRECT_FN
#error SCALAPACK_PHEGVX_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVX_LABEL
#error SCALAPACK_PHEGVX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVX_TYPE
#error SCALAPACK_PHEGVX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVX_REAL_TYPE
#error SCALAPACK_PHEGVX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVX_VALUE
#error SCALAPACK_PHEGVX_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVX_ASSERT_COMPLEX_EQ
#error SCALAPACK_PHEGVX_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEGVX_ASSERT_REAL_EQ
#error SCALAPACK_PHEGVX_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void phegvx_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void phegvx_assert_complex_array_eq(const SCALAPACK_PHEGVX_TYPE *actual,
                                           const SCALAPACK_PHEGVX_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEGVX_ASSERT_COMPLEX_EQ(actual[index], expected[index], label);
    }
}

static void phegvx_assert_real_array_eq(const SCALAPACK_PHEGVX_REAL_TYPE *actual,
                                        const SCALAPACK_PHEGVX_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEGVX_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void phegvx_assert_int_array_eq(const int *actual, const int *expected, int count, const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        ASSERT_EQ_INT(actual[index], expected[index], label);
    }
}

static void test_all_eigenpairs_match_direct_and_ignore_scalapack_only_outputs(void) {
    TEST_SUITE(SCALAPACK_PHEGVX_LABEL " basic");
    TEST_CASE(SCALAPACK_PHEGVX_LABEL ": all-eigenpair path matches direct call while offsets, descriptors, and ScaLAPACK-only outputs are ignored");

    {
        int itype = 1;
        char jobz = 'V';
        char range = 'A';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldz = 2;
        int lwork = 64;
        int lrwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        SCALAPACK_PHEGVX_REAL_TYPE vl = 0;
        SCALAPACK_PHEGVX_REAL_TYPE vu = 0;
        int il = 1;
        int iu = 2;
        SCALAPACK_PHEGVX_REAL_TYPE abstol = 0;
        SCALAPACK_PHEGVX_REAL_TYPE expected_orfac = (SCALAPACK_PHEGVX_REAL_TYPE)-1.0;
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_orfac = expected_orfac;
        int ia = 5;
        int ja = 10;
        int ib = 15;
        int jb = 20;
        int iz = 25;
        int jz = 30;
        int desca[9];
        int descb[9];
        int descz[9];
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};
        int direct_ifail[2] = {0};
        int wrapper_ifail[2] = {0};
        int expected_iclustr[4] = {11, 12, 13, 14};
        int wrapper_iclustr[4];
        SCALAPACK_PHEGVX_REAL_TYPE expected_gap[4] = {
            (SCALAPACK_PHEGVX_REAL_TYPE)1.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)2.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)3.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)4.0,
        };
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_gap[4];
        SCALAPACK_PHEGVX_TYPE direct_a[4] = {
            SCALAPACK_PHEGVX_VALUE(2.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHEGVX_TYPE direct_b[4] = {
            SCALAPACK_PHEGVX_VALUE(1.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(2.0, 0.0),
        };
        SCALAPACK_PHEGVX_TYPE wrapper_a[4];
        SCALAPACK_PHEGVX_TYPE wrapper_b[4];
        SCALAPACK_PHEGVX_REAL_TYPE direct_w[2] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_w[2] = {0};
        SCALAPACK_PHEGVX_TYPE direct_z[4] = {0};
        SCALAPACK_PHEGVX_TYPE wrapper_z[4] = {0};
        SCALAPACK_PHEGVX_TYPE direct_work[64] = {0};
        SCALAPACK_PHEGVX_TYPE wrapper_work[64] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE direct_rwork[64] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_rwork[64] = {0};

        phegvx_fill_desc(desca, 100);
        phegvx_fill_desc(descb, 200);
        phegvx_fill_desc(descz, 300);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));
        memcpy(wrapper_iclustr, expected_iclustr, sizeof(expected_iclustr));
        memcpy(wrapper_gap, expected_gap, sizeof(expected_gap));

        SCALAPACK_PHEGVX_DIRECT_FN(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu,
                                   &il, &iu, &abstol, &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork,
                                   direct_rwork, direct_iwork, direct_ifail, &info_direct);
        SCALAPACK_PHEGVX_FN(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                            descb, &vl, &vu, &il, &iu, &abstol, &m_wrapper, wrapper_w, wrapper_z, &iz, &jz,
                            descz, &wrapper_orfac, wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork,
                            &liwork, wrapper_ifail, wrapper_iclustr, wrapper_gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGVX_LABEL " all info");
        ASSERT_EQ_INT(m_wrapper, m_direct, SCALAPACK_PHEGVX_LABEL " all m");
        phegvx_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEGVX_LABEL " all a");
        phegvx_assert_complex_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PHEGVX_LABEL " all b");
        phegvx_assert_real_array_eq(wrapper_w, direct_w, m_direct, SCALAPACK_PHEGVX_LABEL " all w");
        phegvx_assert_complex_array_eq(wrapper_z, direct_z, 4, SCALAPACK_PHEGVX_LABEL " all z");
        phegvx_assert_int_array_eq(wrapper_ifail, direct_ifail, 2, SCALAPACK_PHEGVX_LABEL " all ifail");
        phegvx_assert_int_array_eq(wrapper_iclustr, expected_iclustr, 4, SCALAPACK_PHEGVX_LABEL " all iclustr");
        phegvx_assert_real_array_eq(wrapper_gap, expected_gap, 4, SCALAPACK_PHEGVX_LABEL " all gap");
        SCALAPACK_PHEGVX_ASSERT_REAL_EQ(wrapper_orfac, expected_orfac, SCALAPACK_PHEGVX_LABEL " all orfac");
    }
}

static void test_index_subset_without_vectors_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHEGVX_LABEL ": index-range eigenvalues-only path matches direct call");

    {
        int itype = 1;
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int ldz = 2;
        int lwork = 64;
        int lrwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        SCALAPACK_PHEGVX_REAL_TYPE vl = 0;
        SCALAPACK_PHEGVX_REAL_TYPE vu = 0;
        int il = 2;
        int iu = 2;
        SCALAPACK_PHEGVX_REAL_TYPE abstol = 0;
        SCALAPACK_PHEGVX_REAL_TYPE expected_orfac = (SCALAPACK_PHEGVX_REAL_TYPE)-2.0;
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_orfac = expected_orfac;
        int ia = 35;
        int ja = 40;
        int ib = 45;
        int jb = 50;
        int iz = 55;
        int jz = 60;
        int desca[9];
        int descb[9];
        int descz[9];
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};
        int direct_ifail[2] = {0};
        int wrapper_ifail[2] = {0};
        int expected_iclustr[4] = {21, 22, 23, 24};
        int wrapper_iclustr[4];
        SCALAPACK_PHEGVX_REAL_TYPE expected_gap[4] = {
            (SCALAPACK_PHEGVX_REAL_TYPE)5.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)6.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)7.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)8.0,
        };
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_gap[4];
        SCALAPACK_PHEGVX_TYPE direct_a[4] = {
            SCALAPACK_PHEGVX_VALUE(3.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(8.0, 0.0),
        };
        SCALAPACK_PHEGVX_TYPE direct_b[4] = {
            SCALAPACK_PHEGVX_VALUE(1.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(0.0, 0.0),
            SCALAPACK_PHEGVX_VALUE(2.0, 0.0),
        };
        SCALAPACK_PHEGVX_TYPE wrapper_a[4];
        SCALAPACK_PHEGVX_TYPE wrapper_b[4];
        SCALAPACK_PHEGVX_REAL_TYPE direct_w[2] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_w[2] = {0};
        SCALAPACK_PHEGVX_TYPE direct_z[4] = {
            SCALAPACK_PHEGVX_VALUE(9.0, 1.0),
            SCALAPACK_PHEGVX_VALUE(8.0, 2.0),
            SCALAPACK_PHEGVX_VALUE(7.0, 3.0),
            SCALAPACK_PHEGVX_VALUE(6.0, 4.0),
        };
        SCALAPACK_PHEGVX_TYPE wrapper_z[4];
        SCALAPACK_PHEGVX_TYPE direct_work[64] = {0};
        SCALAPACK_PHEGVX_TYPE wrapper_work[64] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE direct_rwork[64] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_rwork[64] = {0};

        phegvx_fill_desc(desca, 400);
        phegvx_fill_desc(descb, 500);
        phegvx_fill_desc(descz, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));
        memcpy(wrapper_z, direct_z, sizeof(direct_z));
        memcpy(wrapper_iclustr, expected_iclustr, sizeof(expected_iclustr));
        memcpy(wrapper_gap, expected_gap, sizeof(expected_gap));

        SCALAPACK_PHEGVX_DIRECT_FN(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu,
                                   &il, &iu, &abstol, &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork,
                                   direct_rwork, direct_iwork, direct_ifail, &info_direct);
        SCALAPACK_PHEGVX_FN(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                            descb, &vl, &vu, &il, &iu, &abstol, &m_wrapper, wrapper_w, wrapper_z, &iz, &jz,
                            descz, &wrapper_orfac, wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork,
                            &liwork, wrapper_ifail, wrapper_iclustr, wrapper_gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGVX_LABEL " index info");
        ASSERT_EQ_INT(m_wrapper, m_direct, SCALAPACK_PHEGVX_LABEL " index m");
        phegvx_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEGVX_LABEL " index a");
        phegvx_assert_complex_array_eq(wrapper_b, direct_b, 4, SCALAPACK_PHEGVX_LABEL " index b");
        phegvx_assert_real_array_eq(wrapper_w, direct_w, m_direct, SCALAPACK_PHEGVX_LABEL " index w");
        phegvx_assert_complex_array_eq(wrapper_z, direct_z, 4, SCALAPACK_PHEGVX_LABEL " index z");
        phegvx_assert_int_array_eq(wrapper_ifail, direct_ifail, 2, SCALAPACK_PHEGVX_LABEL " index ifail");
        phegvx_assert_int_array_eq(wrapper_iclustr, expected_iclustr, 4, SCALAPACK_PHEGVX_LABEL " index iclustr");
        phegvx_assert_real_array_eq(wrapper_gap, expected_gap, 4, SCALAPACK_PHEGVX_LABEL " index gap");
        SCALAPACK_PHEGVX_ASSERT_REAL_EQ(wrapper_orfac, expected_orfac, SCALAPACK_PHEGVX_LABEL " index orfac");
    }
}

static void test_value_range_singleton_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHEGVX_LABEL ": value-range singleton path matches direct call");

    {
        int itype = 1;
        char jobz = 'V';
        char range = 'V';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldz = 1;
        int lwork = 32;
        int lrwork = 32;
        int liwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        SCALAPACK_PHEGVX_REAL_TYPE vl = (SCALAPACK_PHEGVX_REAL_TYPE)1.0;
        SCALAPACK_PHEGVX_REAL_TYPE vu = (SCALAPACK_PHEGVX_REAL_TYPE)3.0;
        int il = 1;
        int iu = 1;
        SCALAPACK_PHEGVX_REAL_TYPE abstol = 0;
        SCALAPACK_PHEGVX_REAL_TYPE expected_orfac = (SCALAPACK_PHEGVX_REAL_TYPE)-3.0;
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_orfac = expected_orfac;
        int ia = 65;
        int ja = 70;
        int ib = 75;
        int jb = 80;
        int iz = 85;
        int jz = 90;
        int desca[9];
        int descb[9];
        int descz[9];
        int direct_iwork[16] = {0};
        int wrapper_iwork[16] = {0};
        int direct_ifail[1] = {0};
        int wrapper_ifail[1] = {0};
        int expected_iclustr[4] = {31, 32, 33, 34};
        int wrapper_iclustr[4];
        SCALAPACK_PHEGVX_REAL_TYPE expected_gap[4] = {
            (SCALAPACK_PHEGVX_REAL_TYPE)9.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)10.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)11.0,
            (SCALAPACK_PHEGVX_REAL_TYPE)12.0,
        };
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_gap[4];
        SCALAPACK_PHEGVX_TYPE direct_a[1] = {SCALAPACK_PHEGVX_VALUE(4.0, 0.0)};
        SCALAPACK_PHEGVX_TYPE direct_b[1] = {SCALAPACK_PHEGVX_VALUE(2.0, 0.0)};
        SCALAPACK_PHEGVX_TYPE wrapper_a[1];
        SCALAPACK_PHEGVX_TYPE wrapper_b[1];
        SCALAPACK_PHEGVX_REAL_TYPE direct_w[1] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_w[1] = {0};
        SCALAPACK_PHEGVX_TYPE direct_z[1] = {0};
        SCALAPACK_PHEGVX_TYPE wrapper_z[1] = {0};
        SCALAPACK_PHEGVX_TYPE direct_work[32] = {0};
        SCALAPACK_PHEGVX_TYPE wrapper_work[32] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE direct_rwork[32] = {0};
        SCALAPACK_PHEGVX_REAL_TYPE wrapper_rwork[32] = {0};

        phegvx_fill_desc(desca, 700);
        phegvx_fill_desc(descb, 800);
        phegvx_fill_desc(descz, 900);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_b, direct_b, sizeof(direct_b));
        memcpy(wrapper_iclustr, expected_iclustr, sizeof(expected_iclustr));
        memcpy(wrapper_gap, expected_gap, sizeof(expected_gap));

        SCALAPACK_PHEGVX_DIRECT_FN(&itype, &jobz, &range, &uplo, &n, direct_a, &lda, direct_b, &ldb, &vl, &vu,
                                   &il, &iu, &abstol, &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork,
                                   direct_rwork, direct_iwork, direct_ifail, &info_direct);
        SCALAPACK_PHEGVX_FN(&itype, &jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_b, &ib, &jb,
                            descb, &vl, &vu, &il, &iu, &abstol, &m_wrapper, wrapper_w, wrapper_z, &iz, &jz,
                            descz, &wrapper_orfac, wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork,
                            &liwork, wrapper_ifail, wrapper_iclustr, wrapper_gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEGVX_LABEL " value info");
        ASSERT_EQ_INT(m_wrapper, m_direct, SCALAPACK_PHEGVX_LABEL " value m");
        phegvx_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PHEGVX_LABEL " value a");
        phegvx_assert_complex_array_eq(wrapper_b, direct_b, 1, SCALAPACK_PHEGVX_LABEL " value b");
        phegvx_assert_real_array_eq(wrapper_w, direct_w, m_direct, SCALAPACK_PHEGVX_LABEL " value w");
        phegvx_assert_complex_array_eq(wrapper_z, direct_z, 1, SCALAPACK_PHEGVX_LABEL " value z");
        phegvx_assert_int_array_eq(wrapper_ifail, direct_ifail, 1, SCALAPACK_PHEGVX_LABEL " value ifail");
        phegvx_assert_int_array_eq(wrapper_iclustr, expected_iclustr, 4, SCALAPACK_PHEGVX_LABEL " value iclustr");
        phegvx_assert_real_array_eq(wrapper_gap, expected_gap, 4, SCALAPACK_PHEGVX_LABEL " value gap");
        SCALAPACK_PHEGVX_ASSERT_REAL_EQ(wrapper_orfac, expected_orfac, SCALAPACK_PHEGVX_LABEL " value orfac");
    }
}

int main(void) {
    reset_test_stats();
    test_all_eigenpairs_match_direct_and_ignore_scalapack_only_outputs();
    test_index_subset_without_vectors_matches_direct();
    test_value_range_singleton_matches_direct();
    print_test_summary(SCALAPACK_PHEGVX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
