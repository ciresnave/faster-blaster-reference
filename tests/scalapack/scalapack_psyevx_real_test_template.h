#ifndef SCALAPACK_PSYEVX_FN
#error SCALAPACK_PSYEVX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEVX_DIRECT_FN
#error SCALAPACK_PSYEVX_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEVX_LABEL
#error SCALAPACK_PSYEVX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEVX_REAL_TYPE
#error SCALAPACK_PSYEVX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYEVX_ASSERT_EQ
#error SCALAPACK_PSYEVX_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void psyevx_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void psyevx_assert_real_array_eq(const SCALAPACK_PSYEVX_REAL_TYPE *actual,
                                        const SCALAPACK_PSYEVX_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PSYEVX_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void psyevx_assert_int_array_eq(const int *actual, const int *expected, int count, const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        ASSERT_EQ_INT(actual[index], expected[index], label);
    }
}

static void test_all_eigenpairs_match_direct_and_ignore_scalapack_only_outputs(void) {
    TEST_SUITE(SCALAPACK_PSYEVX_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYEVX_LABEL ": all-eigenpair path matches direct call while ScaLAPACK-only outputs stay untouched");

    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldz = 2;
        int lwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        int expected_nz = 17;
        int wrapper_nz = expected_nz;
        SCALAPACK_PSYEVX_REAL_TYPE vl = 0.0;
        SCALAPACK_PSYEVX_REAL_TYPE vu = 0.0;
        int il = 1;
        int iu = 2;
        SCALAPACK_PSYEVX_REAL_TYPE abstol = 0.0;
        SCALAPACK_PSYEVX_REAL_TYPE expected_orfac = -1.0;
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_orfac = expected_orfac;
        int ia = 5;
        int ja = 10;
        int iz = 15;
        int jz = 20;
        int desca[9];
        int descz[9];
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};
        int direct_ifail[2] = {0};
        int wrapper_ifail[2] = {0};
        int expected_iclustr[4] = {11, 12, 13, 14};
        int wrapper_iclustr[4];
        SCALAPACK_PSYEVX_REAL_TYPE expected_gap[4] = {1.0, 2.0, 3.0, 4.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_gap[4];
        SCALAPACK_PSYEVX_REAL_TYPE direct_a[4] = {2.0, 0.0, 0.0, 5.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_a[4];
        SCALAPACK_PSYEVX_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVX_REAL_TYPE direct_z[4] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_z[4] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE direct_work[64] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_work[64] = {0.0};

        psyevx_fill_desc(desca, 100);
        psyevx_fill_desc(descz, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_iclustr, expected_iclustr, sizeof(expected_iclustr));
        memcpy(wrapper_gap, expected_gap, sizeof(expected_gap));

        SCALAPACK_PSYEVX_DIRECT_FN(&jobz, &range, &uplo, &n, direct_a, &lda, &vl, &vu, &il, &iu, &abstol,
                                   &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_iwork,
                                   direct_ifail, &info_direct);
        SCALAPACK_PSYEVX_FN(&jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, &vl, &vu, &il, &iu, &abstol,
                            &m_wrapper, &wrapper_nz, wrapper_w, &wrapper_orfac, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_iwork, &liwork, wrapper_ifail, wrapper_iclustr,
                            wrapper_gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEVX_LABEL " all info");
        ASSERT_EQ_INT(m_wrapper, m_direct, SCALAPACK_PSYEVX_LABEL " all m");
        ASSERT_EQ_INT(wrapper_nz, expected_nz, SCALAPACK_PSYEVX_LABEL " all nz");
        psyevx_assert_real_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYEVX_LABEL " all a");
        psyevx_assert_real_array_eq(wrapper_w, direct_w, m_direct, SCALAPACK_PSYEVX_LABEL " all w");
        psyevx_assert_real_array_eq(wrapper_z, direct_z, 4, SCALAPACK_PSYEVX_LABEL " all z");
        psyevx_assert_int_array_eq(wrapper_iwork, direct_iwork, 32, SCALAPACK_PSYEVX_LABEL " all iwork");
        psyevx_assert_int_array_eq(wrapper_ifail, direct_ifail, 2, SCALAPACK_PSYEVX_LABEL " all ifail");
        psyevx_assert_int_array_eq(wrapper_iclustr, expected_iclustr, 4, SCALAPACK_PSYEVX_LABEL " all iclustr");
        psyevx_assert_real_array_eq(wrapper_gap, expected_gap, 4, SCALAPACK_PSYEVX_LABEL " all gap");
        SCALAPACK_PSYEVX_ASSERT_EQ(wrapper_orfac, expected_orfac, SCALAPACK_PSYEVX_LABEL " all orfac");
    }
}

static void test_index_subset_without_vectors_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYEVX_LABEL ": index-range eigenvalues-only path matches direct call");

    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ldz = 2;
        int lwork = 64;
        int liwork = 32;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        int expected_nz = 27;
        int wrapper_nz = expected_nz;
        SCALAPACK_PSYEVX_REAL_TYPE vl = 0.0;
        SCALAPACK_PSYEVX_REAL_TYPE vu = 0.0;
        int il = 2;
        int iu = 2;
        SCALAPACK_PSYEVX_REAL_TYPE abstol = 0.0;
        SCALAPACK_PSYEVX_REAL_TYPE expected_orfac = -2.0;
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_orfac = expected_orfac;
        int ia = 25;
        int ja = 30;
        int iz = 35;
        int jz = 40;
        int desca[9];
        int descz[9];
        int direct_iwork[32] = {0};
        int wrapper_iwork[32] = {0};
        int direct_ifail[2] = {0};
        int wrapper_ifail[2] = {0};
        int expected_iclustr[4] = {21, 22, 23, 24};
        int wrapper_iclustr[4];
        SCALAPACK_PSYEVX_REAL_TYPE expected_gap[4] = {5.0, 6.0, 7.0, 8.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_gap[4];
        SCALAPACK_PSYEVX_REAL_TYPE direct_a[4] = {3.0, 0.0, 0.0, 8.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_a[4];
        SCALAPACK_PSYEVX_REAL_TYPE direct_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_w[2] = {0.0, 0.0};
        SCALAPACK_PSYEVX_REAL_TYPE direct_z[4] = {9.0, 8.0, 7.0, 6.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_z[4];
        SCALAPACK_PSYEVX_REAL_TYPE direct_work[64] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_work[64] = {0.0};

        psyevx_fill_desc(desca, 300);
        psyevx_fill_desc(descz, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, direct_z, sizeof(direct_z));
        memcpy(wrapper_iclustr, expected_iclustr, sizeof(expected_iclustr));
        memcpy(wrapper_gap, expected_gap, sizeof(expected_gap));

        SCALAPACK_PSYEVX_DIRECT_FN(&jobz, &range, &uplo, &n, direct_a, &lda, &vl, &vu, &il, &iu, &abstol,
                                   &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_iwork,
                                   direct_ifail, &info_direct);
        SCALAPACK_PSYEVX_FN(&jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, &vl, &vu, &il, &iu, &abstol,
                            &m_wrapper, &wrapper_nz, wrapper_w, &wrapper_orfac, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_iwork, &liwork, wrapper_ifail, wrapper_iclustr,
                            wrapper_gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEVX_LABEL " index info");
        ASSERT_EQ_INT(m_wrapper, m_direct, SCALAPACK_PSYEVX_LABEL " index m");
        ASSERT_EQ_INT(wrapper_nz, expected_nz, SCALAPACK_PSYEVX_LABEL " index nz");
        psyevx_assert_real_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PSYEVX_LABEL " index a");
        psyevx_assert_real_array_eq(wrapper_w, direct_w, m_direct, SCALAPACK_PSYEVX_LABEL " index w");
        psyevx_assert_real_array_eq(wrapper_z, direct_z, 4, SCALAPACK_PSYEVX_LABEL " index z");
        psyevx_assert_int_array_eq(wrapper_iwork, direct_iwork, 32, SCALAPACK_PSYEVX_LABEL " index iwork");
        psyevx_assert_int_array_eq(wrapper_ifail, direct_ifail, 2, SCALAPACK_PSYEVX_LABEL " index ifail");
        psyevx_assert_int_array_eq(wrapper_iclustr, expected_iclustr, 4, SCALAPACK_PSYEVX_LABEL " index iclustr");
        psyevx_assert_real_array_eq(wrapper_gap, expected_gap, 4, SCALAPACK_PSYEVX_LABEL " index gap");
        SCALAPACK_PSYEVX_ASSERT_EQ(wrapper_orfac, expected_orfac, SCALAPACK_PSYEVX_LABEL " index orfac");
    }
}

static void test_zero_n_quick_return_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYEVX_LABEL ": n=0 quick return matches direct call");

    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int ldz = 1;
        int lwork = 1;
        int liwork = 1;
        int info_direct = 123;
        int info_wrapper = 123;
        int m_direct = -1;
        int m_wrapper = -1;
        int expected_nz = 37;
        int wrapper_nz = expected_nz;
        SCALAPACK_PSYEVX_REAL_TYPE vl = 0.0;
        SCALAPACK_PSYEVX_REAL_TYPE vu = 0.0;
        int il = 1;
        int iu = 1;
        SCALAPACK_PSYEVX_REAL_TYPE abstol = 0.0;
        SCALAPACK_PSYEVX_REAL_TYPE expected_orfac = -3.0;
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_orfac = expected_orfac;
        int ia = 45;
        int ja = 50;
        int iz = 55;
        int jz = 60;
        int desca[9];
        int descz[9];
        int direct_iwork[1] = {-4};
        int wrapper_iwork[1] = {-4};
        int direct_ifail[1] = {-5};
        int wrapper_ifail[1] = {-5};
        int expected_iclustr[4] = {31, 32, 33, 34};
        int wrapper_iclustr[4];
        SCALAPACK_PSYEVX_REAL_TYPE expected_gap[4] = {9.0, 10.0, 11.0, 12.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_gap[4];
        SCALAPACK_PSYEVX_REAL_TYPE direct_a[1] = {4.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_a[1];
        SCALAPACK_PSYEVX_REAL_TYPE direct_w[1] = {-1.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_w[1] = {-1.0};
        SCALAPACK_PSYEVX_REAL_TYPE direct_z[1] = {-2.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_z[1];
        SCALAPACK_PSYEVX_REAL_TYPE direct_work[1] = {-3.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_work[1] = {-3.0};

        psyevx_fill_desc(desca, 500);
        psyevx_fill_desc(descz, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, direct_z, sizeof(direct_z));
        memcpy(wrapper_iclustr, expected_iclustr, sizeof(expected_iclustr));
        memcpy(wrapper_gap, expected_gap, sizeof(expected_gap));

        SCALAPACK_PSYEVX_DIRECT_FN(&jobz, &range, &uplo, &n, direct_a, &lda, &vl, &vu, &il, &iu, &abstol,
                                   &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_iwork,
                                   direct_ifail, &info_direct);
        SCALAPACK_PSYEVX_FN(&jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, &vl, &vu, &il, &iu, &abstol,
                            &m_wrapper, &wrapper_nz, wrapper_w, &wrapper_orfac, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_iwork, &liwork, wrapper_ifail, wrapper_iclustr,
                            wrapper_gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEVX_LABEL " n-zero info");
        ASSERT_EQ_INT(m_wrapper, m_direct, SCALAPACK_PSYEVX_LABEL " n-zero m");
        ASSERT_EQ_INT(wrapper_nz, expected_nz, SCALAPACK_PSYEVX_LABEL " n-zero nz");
        psyevx_assert_real_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYEVX_LABEL " n-zero a");
        psyevx_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PSYEVX_LABEL " n-zero w");
        psyevx_assert_real_array_eq(wrapper_z, direct_z, 1, SCALAPACK_PSYEVX_LABEL " n-zero z");
        psyevx_assert_real_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PSYEVX_LABEL " n-zero work");
        psyevx_assert_int_array_eq(wrapper_iwork, direct_iwork, 1, SCALAPACK_PSYEVX_LABEL " n-zero iwork");
        psyevx_assert_int_array_eq(wrapper_ifail, direct_ifail, 1, SCALAPACK_PSYEVX_LABEL " n-zero ifail");
        psyevx_assert_int_array_eq(wrapper_iclustr, expected_iclustr, 4, SCALAPACK_PSYEVX_LABEL " n-zero iclustr");
        psyevx_assert_real_array_eq(wrapper_gap, expected_gap, 4, SCALAPACK_PSYEVX_LABEL " n-zero gap");
        SCALAPACK_PSYEVX_ASSERT_EQ(wrapper_orfac, expected_orfac, SCALAPACK_PSYEVX_LABEL " n-zero orfac");
    }
}

static void test_value_range_singleton_matches_direct(void) {
    TEST_CASE(SCALAPACK_PSYEVX_LABEL ": value-range singleton path matches direct call");

    {
        char jobz = 'V';
        char range = 'V';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int ldz = 1;
        int lwork = 32;
        int liwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int m_direct = 0;
        int m_wrapper = 0;
        int expected_nz = 47;
        int wrapper_nz = expected_nz;
        SCALAPACK_PSYEVX_REAL_TYPE vl = 1.0;
        SCALAPACK_PSYEVX_REAL_TYPE vu = 5.0;
        int il = 1;
        int iu = 1;
        SCALAPACK_PSYEVX_REAL_TYPE abstol = 0.0;
        SCALAPACK_PSYEVX_REAL_TYPE expected_orfac = -4.0;
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_orfac = expected_orfac;
        int ia = 65;
        int ja = 70;
        int iz = 75;
        int jz = 80;
        int desca[9];
        int descz[9];
        int direct_iwork[16] = {0};
        int wrapper_iwork[16] = {0};
        int direct_ifail[1] = {0};
        int wrapper_ifail[1] = {0};
        int expected_iclustr[4] = {41, 42, 43, 44};
        int wrapper_iclustr[4];
        SCALAPACK_PSYEVX_REAL_TYPE expected_gap[4] = {13.0, 14.0, 15.0, 16.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_gap[4];
        SCALAPACK_PSYEVX_REAL_TYPE direct_a[1] = {4.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_a[1];
        SCALAPACK_PSYEVX_REAL_TYPE direct_w[1] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_w[1] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE direct_z[1] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_z[1] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE direct_work[32] = {0.0};
        SCALAPACK_PSYEVX_REAL_TYPE wrapper_work[32] = {0.0};

        psyevx_fill_desc(desca, 700);
        psyevx_fill_desc(descz, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_iclustr, expected_iclustr, sizeof(expected_iclustr));
        memcpy(wrapper_gap, expected_gap, sizeof(expected_gap));

        SCALAPACK_PSYEVX_DIRECT_FN(&jobz, &range, &uplo, &n, direct_a, &lda, &vl, &vu, &il, &iu, &abstol,
                                   &m_direct, direct_w, direct_z, &ldz, direct_work, &lwork, direct_iwork,
                                   direct_ifail, &info_direct);
        SCALAPACK_PSYEVX_FN(&jobz, &range, &uplo, &n, wrapper_a, &ia, &ja, desca, &vl, &vu, &il, &iu, &abstol,
                            &m_wrapper, &wrapper_nz, wrapper_w, &wrapper_orfac, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_iwork, &liwork, wrapper_ifail, wrapper_iclustr,
                            wrapper_gap, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PSYEVX_LABEL " value info");
        ASSERT_EQ_INT(m_wrapper, m_direct, SCALAPACK_PSYEVX_LABEL " value m");
        ASSERT_EQ_INT(wrapper_nz, expected_nz, SCALAPACK_PSYEVX_LABEL " value nz");
        psyevx_assert_real_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PSYEVX_LABEL " value a");
        psyevx_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PSYEVX_LABEL " value w");
        psyevx_assert_real_array_eq(wrapper_z, direct_z, 1, SCALAPACK_PSYEVX_LABEL " value z");
        psyevx_assert_int_array_eq(wrapper_ifail, direct_ifail, 1, SCALAPACK_PSYEVX_LABEL " value ifail");
        psyevx_assert_int_array_eq(wrapper_iclustr, expected_iclustr, 4, SCALAPACK_PSYEVX_LABEL " value iclustr");
        psyevx_assert_real_array_eq(wrapper_gap, expected_gap, 4, SCALAPACK_PSYEVX_LABEL " value gap");
        SCALAPACK_PSYEVX_ASSERT_EQ(wrapper_orfac, expected_orfac, SCALAPACK_PSYEVX_LABEL " value orfac");
    }
}

int main(void) {
    srand(42);
    reset_test_stats();
    test_all_eigenpairs_match_direct_and_ignore_scalapack_only_outputs();
    test_index_subset_without_vectors_matches_direct();
    test_zero_n_quick_return_matches_direct();
    test_value_range_singleton_matches_direct();
    print_test_summary(SCALAPACK_PSYEVX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}