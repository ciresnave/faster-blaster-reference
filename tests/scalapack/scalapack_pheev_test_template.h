#ifndef SCALAPACK_PHEEV_FN
#error SCALAPACK_PHEEV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEV_DIRECT_FN
#error SCALAPACK_PHEEV_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEV_LABEL
#error SCALAPACK_PHEEV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEV_TYPE
#error SCALAPACK_PHEEV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEV_REAL_TYPE
#error SCALAPACK_PHEEV_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEV_VALUE
#error SCALAPACK_PHEEV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEV_ASSERT_COMPLEX_EQ
#error SCALAPACK_PHEEV_ASSERT_COMPLEX_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEEV_ASSERT_REAL_EQ
#error SCALAPACK_PHEEV_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void pheev_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void pheev_assert_complex_array_eq(const SCALAPACK_PHEEV_TYPE *actual,
                                          const SCALAPACK_PHEEV_TYPE *expected,
                                          int count,
                                          const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEEV_ASSERT_COMPLEX_EQ(actual[index], expected[index], label);
    }
}

static void pheev_assert_real_array_eq(const SCALAPACK_PHEEV_REAL_TYPE *actual,
                                       const SCALAPACK_PHEEV_REAL_TYPE *expected,
                                       int count,
                                       const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHEEV_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_eigenvectors_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PHEEV_LABEL " basic");
    TEST_CASE(SCALAPACK_PHEEV_LABEL ": eigenvector path matches direct driver while offsets and descriptors are ignored");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 8;
        int lrwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 5;
        int ja = 10;
        int iz = 15;
        int jz = 20;
        int desca[9];
        int descz[9];
        SCALAPACK_PHEEV_TYPE direct_a[4] = {
            SCALAPACK_PHEEV_VALUE(2.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(5.0, 0.0),
        };
        SCALAPACK_PHEEV_TYPE wrapper_a[4];
        SCALAPACK_PHEEV_REAL_TYPE direct_w[2] = {0, 0};
        SCALAPACK_PHEEV_REAL_TYPE wrapper_w[2] = {0, 0};
        SCALAPACK_PHEEV_TYPE wrapper_z[4] = {
            SCALAPACK_PHEEV_VALUE(-1.0, 1.0),
            SCALAPACK_PHEEV_VALUE(-2.0, 2.0),
            SCALAPACK_PHEEV_VALUE(-3.0, 3.0),
            SCALAPACK_PHEEV_VALUE(-4.0, 4.0),
        };
        SCALAPACK_PHEEV_TYPE direct_work[8] = {
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEV_TYPE wrapper_work[8] = {
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEV_REAL_TYPE direct_rwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        SCALAPACK_PHEEV_REAL_TYPE wrapper_rwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};

        pheev_fill_desc(desca, 100);
        pheev_fill_desc(descz, 200);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PHEEV_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_rwork,
                                  &info_direct);
        SCALAPACK_PHEEV_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                           wrapper_work, &lwork, wrapper_rwork, &lrwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEEV_LABEL " vectors info");
        pheev_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEEV_LABEL " vectors a");
        pheev_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEEV_LABEL " vectors w");
        pheev_assert_complex_array_eq(wrapper_z, direct_a, 4, SCALAPACK_PHEEV_LABEL " vectors z");
    }
}

static void test_eigenvalues_only_match_direct_and_leave_z_unchanged(void) {
    TEST_CASE(SCALAPACK_PHEEV_LABEL ": eigenvalues-only path matches direct driver and leaves z unchanged");

    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int lwork = 8;
        int lrwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 25;
        int ja = 30;
        int iz = 35;
        int jz = 40;
        int desca[9];
        int descz[9];
        SCALAPACK_PHEEV_TYPE direct_a[4] = {
            SCALAPACK_PHEEV_VALUE(3.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(8.0, 0.0),
        };
        SCALAPACK_PHEEV_TYPE wrapper_a[4];
        SCALAPACK_PHEEV_REAL_TYPE direct_w[2] = {0, 0};
        SCALAPACK_PHEEV_REAL_TYPE wrapper_w[2] = {0, 0};
        SCALAPACK_PHEEV_TYPE expected_z[4] = {
            SCALAPACK_PHEEV_VALUE(9.0, 1.0),
            SCALAPACK_PHEEV_VALUE(8.0, 2.0),
            SCALAPACK_PHEEV_VALUE(7.0, 3.0),
            SCALAPACK_PHEEV_VALUE(6.0, 4.0),
        };
        SCALAPACK_PHEEV_TYPE wrapper_z[4];
        SCALAPACK_PHEEV_TYPE direct_work[8] = {
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEV_TYPE wrapper_work[8] = {
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEV_REAL_TYPE direct_rwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        SCALAPACK_PHEEV_REAL_TYPE wrapper_rwork[8] = {0, 0, 0, 0, 0, 0, 0, 0};

        pheev_fill_desc(desca, 300);
        pheev_fill_desc(descz, 400);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));
        memcpy(wrapper_z, expected_z, sizeof(expected_z));

        SCALAPACK_PHEEV_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_rwork,
                                  &info_direct);
        SCALAPACK_PHEEV_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                           wrapper_work, &lwork, wrapper_rwork, &lrwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEEV_LABEL " values info");
        pheev_assert_complex_array_eq(wrapper_a, direct_a, 4, SCALAPACK_PHEEV_LABEL " values a");
        pheev_assert_real_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHEEV_LABEL " values w");
        pheev_assert_complex_array_eq(wrapper_z, expected_z, 4, SCALAPACK_PHEEV_LABEL " values z");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHEEV_LABEL ": singleton matrix path matches direct driver");

    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        int lwork = 4;
        int lrwork = 4;
        int info_direct = 0;
        int info_wrapper = 0;
        int ia = 45;
        int ja = 50;
        int iz = 55;
        int jz = 60;
        int desca[9];
        int descz[9];
        SCALAPACK_PHEEV_TYPE direct_a[1] = {SCALAPACK_PHEEV_VALUE(4.0, 0.0)};
        SCALAPACK_PHEEV_TYPE wrapper_a[1];
        SCALAPACK_PHEEV_REAL_TYPE direct_w[1] = {0};
        SCALAPACK_PHEEV_REAL_TYPE wrapper_w[1] = {0};
        SCALAPACK_PHEEV_TYPE wrapper_z[1] = {SCALAPACK_PHEEV_VALUE(-5.0, 5.0)};
        SCALAPACK_PHEEV_TYPE direct_work[4] = {
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEV_TYPE wrapper_work[4] = {
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
            SCALAPACK_PHEEV_VALUE(0.0, 0.0), SCALAPACK_PHEEV_VALUE(0.0, 0.0),
        };
        SCALAPACK_PHEEV_REAL_TYPE direct_rwork[4] = {0, 0, 0, 0};
        SCALAPACK_PHEEV_REAL_TYPE wrapper_rwork[4] = {0, 0, 0, 0};

        pheev_fill_desc(desca, 500);
        pheev_fill_desc(descz, 600);
        memcpy(wrapper_a, direct_a, sizeof(direct_a));

        SCALAPACK_PHEEV_DIRECT_FN(&jobz, &uplo, &n, direct_a, &lda, direct_w, direct_work, &lwork, direct_rwork,
                                  &info_direct);
        SCALAPACK_PHEEV_FN(&jobz, &uplo, &n, wrapper_a, &ia, &ja, desca, wrapper_w, wrapper_z, &iz, &jz, descz,
                           wrapper_work, &lwork, wrapper_rwork, &lrwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHEEV_LABEL " singleton info");
        pheev_assert_complex_array_eq(wrapper_a, direct_a, 1, SCALAPACK_PHEEV_LABEL " singleton a");
        pheev_assert_real_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PHEEV_LABEL " singleton w");
        pheev_assert_complex_array_eq(wrapper_z, direct_a, 1, SCALAPACK_PHEEV_LABEL " singleton z");
    }
}

int main(void) {
    reset_test_stats();
    test_eigenvectors_match_direct_and_ignore_offsets();
    test_eigenvalues_only_match_direct_and_leave_z_unchanged();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PHEEV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
