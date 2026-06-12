#ifndef SCALAPACK_PHEEVD_FN
#error SCALAPACK_PHEEVD_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEVD_DIRECT_FN
#error SCALAPACK_PHEEVD_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEVD_LABEL
#error SCALAPACK_PHEEVD_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEVD_TYPE
#error SCALAPACK_PHEEVD_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEVD_REAL_TYPE
#error SCALAPACK_PHEEVD_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEVD_VALUE
#error SCALAPACK_PHEEVD_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEVD_ASSERT_COMPLEX_EQ
#error SCALAPACK_PHEEVD_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEVD_ASSERT_REAL_EQ
#error SCALAPACK_PHEEVD_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pheevd_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pheevd_assert_complex_array_eq(const SCALAPACK_PHEEVD_TYPE *actual,
                                           const SCALAPACK_PHEEVD_TYPE *expected,
                                           int count,
                                           const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEEVD_ASSERT_COMPLEX_EQ(actual[index], expected[index], label);
    }
}

static void pheevd_assert_real_array_eq(const SCALAPACK_PHEEVD_REAL_TYPE *actual,
                                        const SCALAPACK_PHEEVD_REAL_TYPE *expected,
                                        int count,
                                        const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEEVD_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_vector_path_matches_direct_and_leaves_z_unchanged(void) {
    TEST_SUITE(SCALAPACK_PHEEVD_LABEL " basic");
    TEST_CASE(SCALAPACK_PHEEVD_LABEL ": vector path matches direct driver while leaving z untouched");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 16;
        int lrwork = 32;
        int liwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int iz = 15;
        int jz = 20;
        int desca[9];
        int descz[9];
        SCALAPACK_PHEEVD_TYPE direct_a[4] = {
            SCALAPACK_PHEEVD_VALUE(2.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_a[4];
        SCALAPACK_PHEEVD_REAL_TYPE direct_w[2] = {0, 0};
        SCALAPACK_PHEEVD_REAL_TYPE wrapper_w[2] = {0, 0};
        SCALAPACK_PHEEVD_TYPE expected_z[4] = {
            SCALAPACK_PHEEVD_VALUE(-1.0, 1.0),
            SCALAPACK_PHEEVD_VALUE(-2.0, 2.0),
            SCALAPACK_PHEEVD_VALUE(-3.0, 3.0),
            SCALAPACK_PHEEVD_VALUE(-4.0, 4.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_z[4];
        SCALAPACK_PHEEVD_TYPE direct_work[16] = {
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_work[16] = {
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEVD_REAL_TYPE direct_rwork[32] = {
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        };
        SCALAPACK_PHEEVD_REAL_TYPE wrapper_rwork[32] = {
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        };
        int direct_iwork[16] = {0};
        int wrapper_iwork[16] = {0};

        pheevd_fill_desc(desca, 100);
        pheevd_fill_desc(descz, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PHEEVD_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_rwork,
                                   &lrwork, direct_iwork, &liwork, &info_direct);
        SCALAPACK_PHEEVD_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEEVD_LABEL " vectors info");
        pheevd_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEEVD_LABEL " vectors a");
        pheevd_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEEVD_LABEL " vectors w");
        pheevd_assert_complex_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PHEEVD_LABEL " vectors z");
    }
}

static void test_eigenvalues_only_match_direct_and_leave_z_unchanged(void) {
    TEST_CASE(SCALAPACK_PHEEVD_LABEL ": eigenvalues-only path matches direct driver and leaves z untouched");

    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 16;
        int lrwork = 32;
        int liwork = 16;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 25;
        int ja = 30;
        int iz = 35;
        int jz = 40;
        int desca[9];
        int descz[9];
        SCALAPACK_PHEEVD_TYPE direct_a[4] = {
            SCALAPACK_PHEEVD_VALUE(3.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(8.0, 0.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_a[4];
        SCALAPACK_PHEEVD_REAL_TYPE direct_w[2] = {0, 0};
        SCALAPACK_PHEEVD_REAL_TYPE wrapper_w[2] = {0, 0};
        SCALAPACK_PHEEVD_TYPE expected_z[4] = {
            SCALAPACK_PHEEVD_VALUE(9.0, 1.0),
            SCALAPACK_PHEEVD_VALUE(8.0, 2.0),
            SCALAPACK_PHEEVD_VALUE(7.0, 3.0),
            SCALAPACK_PHEEVD_VALUE(6.0, 4.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_z[4];
        SCALAPACK_PHEEVD_TYPE direct_work[16] = {
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_work[16] = {
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEVD_REAL_TYPE direct_rwork[32] = {
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        };
        SCALAPACK_PHEEVD_REAL_TYPE wrapper_rwork[32] = {
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        };
        int direct_iwork[16] = {0};
        int wrapper_iwork[16] = {0};

        pheevd_fill_desc(desca, 300);
        pheevd_fill_desc(descz, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PHEEVD_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_rwork,
                                   &lrwork, direct_iwork, &liwork, &info_direct);
        SCALAPACK_PHEEVD_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEEVD_LABEL " values info");
        pheevd_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEEVD_LABEL " values a");
        pheevd_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEEVD_LABEL " values w");
        pheevd_assert_complex_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PHEEVD_LABEL " values z");
    }
}

static void test_workspace_query_matches_direct_and_keeps_z_untouched(void) {
    TEST_CASE(SCALAPACK_PHEEVD_LABEL ": workspace query matches direct driver and keeps z untouched");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int lrwork = -1;
        int liwork = -1;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 41;
        int ja = 42;
        int iz = 43;
        int jz = 44;
        int desca[9];
        int descz[9];
        SCALAPACK_PHEEVD_TYPE direct_a[4] = {
            SCALAPACK_PHEEVD_VALUE(2.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_a[4];
        SCALAPACK_PHEEVD_REAL_TYPE direct_w[2] = {0, 0};
        SCALAPACK_PHEEVD_REAL_TYPE wrapper_w[2] = {0, 0};
        SCALAPACK_PHEEVD_TYPE direct_work[1] = {SCALAPACK_PHEEVD_VALUE(0.0, 0.0)};
        SCALAPACK_PHEEVD_TYPE wrapper_work[1] = {SCALAPACK_PHEEVD_VALUE(0.0, 0.0)};
        SCALAPACK_PHEEVD_REAL_TYPE direct_rwork[1] = {0};
        SCALAPACK_PHEEVD_REAL_TYPE wrapper_rwork[1] = {0};
        int direct_iwork[1] = {0};
        int wrapper_iwork[1] = {0};
        SCALAPACK_PHEEVD_TYPE expected_z[4] = {
            SCALAPACK_PHEEVD_VALUE(1.0, 9.0),
            SCALAPACK_PHEEVD_VALUE(2.0, 8.0),
            SCALAPACK_PHEEVD_VALUE(3.0, 7.0),
            SCALAPACK_PHEEVD_VALUE(4.0, 6.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_z[4];

        pheevd_fill_desc(desca, 700);
        pheevd_fill_desc(descz, 800);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PHEEVD_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_rwork,
                                   &lrwork, direct_iwork, &liwork, &info_direct);
        SCALAPACK_PHEEVD_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEEVD_LABEL " workspace query info");
        pheevd_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEEVD_LABEL " workspace query a");
        pheevd_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEEVD_LABEL " workspace query w");
        pheevd_assert_complex_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PHEEVD_LABEL " workspace query work");
        pheevd_assert_real_array_eq(wrapper_rwork, direct_rwork, 1, SCALAPACK_PHEEVD_LABEL " workspace query rwork");
        ASSERT_EQ_INT(wrapper_iwork[0], direct_iwork[0], SCALAPACK_PHEEVD_LABEL " workspace query iwork");
        pheevd_assert_complex_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PHEEVD_LABEL " workspace query z");
    }
}

static void test_singleton_matrix_matches_direct_and_leaves_z_unchanged(void) {
    TEST_CASE(SCALAPACK_PHEEVD_LABEL ": singleton matrix path matches direct driver and keeps z untouched");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 16;
        int lrwork = 16;
        int liwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 45;
        int ja = 50;
        int iz = 55;
        int jz = 60;
        int desca[9];
        int descz[9];
        SCALAPACK_PHEEVD_TYPE direct_a[1] = {SCALAPACK_PHEEVD_VALUE(4.0, 0.0)};
        SCALAPACK_PHEEVD_TYPE wrapper_a[1];
        SCALAPACK_PHEEVD_REAL_TYPE direct_w[1] = {0};
        SCALAPACK_PHEEVD_REAL_TYPE wrapper_w[1] = {0};
        SCALAPACK_PHEEVD_TYPE expected_z[1] = {SCALAPACK_PHEEVD_VALUE(-5.0, 5.0)};
        SCALAPACK_PHEEVD_TYPE wrapper_z[1];
        SCALAPACK_PHEEVD_TYPE direct_work[16] = {
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEVD_TYPE wrapper_work[16] = {
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
            SCALAPACK_PHEEVD_VALUE(0.0, 0.0), SCALAPACK_PHEEVD_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEVD_REAL_TYPE direct_rwork[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        SCALAPACK_PHEEVD_REAL_TYPE wrapper_rwork[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        int direct_iwork[8] = {0};
        int wrapper_iwork[8] = {0};

        pheevd_fill_desc(desca, 500);
        pheevd_fill_desc(descz, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PHEEVD_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_rwork,
                                   &lrwork, direct_iwork, &liwork, &info_direct);
        SCALAPACK_PHEEVD_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                            wrapper_work, &lwork, wrapper_rwork, &lrwork, wrapper_iwork, &liwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEEVD_LABEL " singleton info");
        pheevd_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PHEEVD_LABEL " singleton a");
        pheevd_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PHEEVD_LABEL " singleton w");
        pheevd_assert_complex_array_eq(wrapper_z, expected_z, 1, SCALAPACK_PHEEVD_LABEL " singleton z");
    }
}

int main(void) {
    reset_test_stats();
    test_vector_path_matches_direct_and_leaves_z_unchanged();
    test_eigenvalues_only_match_direct_and_leave_z_unchanged();
    test_workspace_query_matches_direct_and_keeps_z_untouched();
    test_singleton_matrix_matches_direct_and_leaves_z_unchanged();
    print_test_summary(SCALAPACK_PHEEVD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
