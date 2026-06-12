#ifndef SCALAPACK_PHSEQR_FN
#error SCALAPACK_PHSEQR_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHSEQR_DIRECT_FN
#error SCALAPACK_PHSEQR_DIRECT_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHSEQR_LABEL
#error SCALAPACK_PHSEQR_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHSEQR_TYPE
#error SCALAPACK_PHSEQR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHSEQR_VALUE
#error SCALAPACK_PHSEQR_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHSEQR_ASSERT_EQ
#error SCALAPACK_PHSEQR_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>
#include <string.h>

static void phseqr_fill_desc(int *desc, int seed) {
    for (int index = 0; index < 9; ++index) {
        desc[index] = seed + index;
    }
}

static void phseqr_assert_array_eq(const SCALAPACK_PHSEQR_TYPE *actual, const SCALAPACK_PHSEQR_TYPE *expected,
                                   int count, const char *label_prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", label_prefix, index);
        SCALAPACK_PHSEQR_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_schur_vectors_match_direct_and_ignore_offsets(void) {
    TEST_SUITE(SCALAPACK_PHSEQR_LABEL " basic");
    TEST_CASE(SCALAPACK_PHSEQR_LABEL ": Schur vectors match direct call while offsets and descriptors are ignored");

    {
        char job = 'S';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 5;
        int jh = 10;
        int iz = 15;
        int jz = 20;
        int desch[9];
        int descz[9];
        SCALAPACK_PHSEQR_TYPE direct_h[4] = {
            SCALAPACK_PHSEQR_VALUE(2.0, 1.0),
            SCALAPACK_PHSEQR_VALUE(0.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(5.0, -2.0),
            SCALAPACK_PHSEQR_VALUE(-3.0, 4.0),
        };
        SCALAPACK_PHSEQR_TYPE wrapper_h[4];
        SCALAPACK_PHSEQR_TYPE direct_w[2] = {0};
        SCALAPACK_PHSEQR_TYPE wrapper_w[2] = {0};
        SCALAPACK_PHSEQR_TYPE direct_z[4] = {
            SCALAPACK_PHSEQR_VALUE(9.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(9.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(9.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(9.0, 0.0),
        };
        SCALAPACK_PHSEQR_TYPE wrapper_z[4] = {
            SCALAPACK_PHSEQR_VALUE(9.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(9.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(9.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(9.0, 0.0),
        };
        SCALAPACK_PHSEQR_TYPE direct_work[8] = {0};
        SCALAPACK_PHSEQR_TYPE wrapper_work[8] = {0};

        phseqr_fill_desc(desch, 100);
        phseqr_fill_desc(descz, 200);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        SCALAPACK_PHSEQR_DIRECT_FN(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_w, direct_z, &ldz, direct_work,
                                   &lwork, &info_direct);
        SCALAPACK_PHSEQR_FN(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_w, wrapper_z, &iz, &jz,
                            descz, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHSEQR_LABEL " schur vectors info");
        phseqr_assert_array_eq(wrapper_h, direct_h, 4, SCALAPACK_PHSEQR_LABEL " schur vectors h");
        phseqr_assert_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHSEQR_LABEL " schur vectors w");
        phseqr_assert_array_eq(wrapper_z, direct_z, 4, SCALAPACK_PHSEQR_LABEL " schur vectors z");
    }
}

static void test_eigenvalues_only_match_direct(void) {
    TEST_CASE(SCALAPACK_PHSEQR_LABEL ": eigenvalues-only path matches direct call");

    {
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 2;
        int lwork = 8;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 25;
        int jh = 30;
        int iz = 35;
        int jz = 40;
        int desch[9];
        int descz[9];
        SCALAPACK_PHSEQR_TYPE direct_h[4] = {
            SCALAPACK_PHSEQR_VALUE(1.0, -1.0),
            SCALAPACK_PHSEQR_VALUE(0.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(2.5, 0.5),
            SCALAPACK_PHSEQR_VALUE(-4.0, 3.0),
        };
        SCALAPACK_PHSEQR_TYPE wrapper_h[4];
        SCALAPACK_PHSEQR_TYPE direct_w[2] = {0};
        SCALAPACK_PHSEQR_TYPE wrapper_w[2] = {0};
        SCALAPACK_PHSEQR_TYPE direct_z[4] = {
            SCALAPACK_PHSEQR_VALUE(7.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(7.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(7.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(7.0, 0.0),
        };
        SCALAPACK_PHSEQR_TYPE wrapper_z[4] = {
            SCALAPACK_PHSEQR_VALUE(7.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(7.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(7.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(7.0, 0.0),
        };
        SCALAPACK_PHSEQR_TYPE direct_work[8] = {0};
        SCALAPACK_PHSEQR_TYPE wrapper_work[8] = {0};

        phseqr_fill_desc(desch, 300);
        phseqr_fill_desc(descz, 400);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        SCALAPACK_PHSEQR_DIRECT_FN(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_w, direct_z, &ldz, direct_work,
                                   &lwork, &info_direct);
        SCALAPACK_PHSEQR_FN(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_w, wrapper_z, &iz, &jz,
                            descz, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHSEQR_LABEL " eigenvalues only info");
        phseqr_assert_array_eq(wrapper_h, direct_h, 4, SCALAPACK_PHSEQR_LABEL " eigenvalues only h");
        phseqr_assert_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHSEQR_LABEL " eigenvalues only w");
        phseqr_assert_array_eq(wrapper_z, direct_z, 4, SCALAPACK_PHSEQR_LABEL " eigenvalues only z");
    }
}

static void test_workspace_query_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHSEQR_LABEL ": workspace query matches direct call");

    {
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int ldz = 2;
        int lwork = -1;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 65;
        int jh = 70;
        int iz = 75;
        int jz = 80;
        int desch[9];
        int descz[9];
        SCALAPACK_PHSEQR_TYPE direct_h[4] = {
            SCALAPACK_PHSEQR_VALUE(1.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(0.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(4.0, 1.0),
            SCALAPACK_PHSEQR_VALUE(3.0, -2.0),
        };
        SCALAPACK_PHSEQR_TYPE wrapper_h[4];
        SCALAPACK_PHSEQR_TYPE direct_w[2] = {0};
        SCALAPACK_PHSEQR_TYPE wrapper_w[2] = {0};
        SCALAPACK_PHSEQR_TYPE direct_z[4] = {
            SCALAPACK_PHSEQR_VALUE(8.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(8.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(8.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(8.0, 0.0),
        };
        SCALAPACK_PHSEQR_TYPE wrapper_z[4] = {
            SCALAPACK_PHSEQR_VALUE(8.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(8.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(8.0, 0.0),
            SCALAPACK_PHSEQR_VALUE(8.0, 0.0),
        };
        SCALAPACK_PHSEQR_TYPE direct_work[1] = {SCALAPACK_PHSEQR_VALUE(0.0, 0.0)};
        SCALAPACK_PHSEQR_TYPE wrapper_work[1] = {SCALAPACK_PHSEQR_VALUE(0.0, 0.0)};

        phseqr_fill_desc(desch, 700);
        phseqr_fill_desc(descz, 800);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        SCALAPACK_PHSEQR_DIRECT_FN(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_w, direct_z, &ldz, direct_work,
                                   &lwork, &info_direct);
        SCALAPACK_PHSEQR_FN(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_w, wrapper_z, &iz, &jz,
                            descz, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHSEQR_LABEL " workspace info");
        phseqr_assert_array_eq(wrapper_h, direct_h, 4, SCALAPACK_PHSEQR_LABEL " workspace h");
        phseqr_assert_array_eq(wrapper_w, direct_w, 2, SCALAPACK_PHSEQR_LABEL " workspace w");
        phseqr_assert_array_eq(wrapper_z, direct_z, 4, SCALAPACK_PHSEQR_LABEL " workspace z");
        phseqr_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PHSEQR_LABEL " workspace work");
    }
}

static void test_invalid_compz_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHSEQR_LABEL ": invalid compz matches direct call");

    {
        char job = 'E';
        char compz = 'X';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 1;
        int ldz = 1;
        int lwork = 1;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 85;
        int jh = 90;
        int iz = 95;
        int jz = 100;
        int desch[9];
        int descz[9];
        SCALAPACK_PHSEQR_TYPE direct_h[1] = {SCALAPACK_PHSEQR_VALUE(2.0, 3.0)};
        SCALAPACK_PHSEQR_TYPE wrapper_h[1];
        SCALAPACK_PHSEQR_TYPE direct_w[1] = {SCALAPACK_PHSEQR_VALUE(0.0, 0.0)};
        SCALAPACK_PHSEQR_TYPE wrapper_w[1] = {SCALAPACK_PHSEQR_VALUE(0.0, 0.0)};
        SCALAPACK_PHSEQR_TYPE direct_z[1] = {SCALAPACK_PHSEQR_VALUE(6.0, 0.0)};
        SCALAPACK_PHSEQR_TYPE wrapper_z[1] = {SCALAPACK_PHSEQR_VALUE(6.0, 0.0)};
        SCALAPACK_PHSEQR_TYPE direct_work[1] = {SCALAPACK_PHSEQR_VALUE(0.0, 0.0)};
        SCALAPACK_PHSEQR_TYPE wrapper_work[1] = {SCALAPACK_PHSEQR_VALUE(0.0, 0.0)};

        phseqr_fill_desc(desch, 900);
        phseqr_fill_desc(descz, 1000);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        SCALAPACK_PHSEQR_DIRECT_FN(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_w, direct_z, &ldz, direct_work,
                                   &lwork, &info_direct);
        SCALAPACK_PHSEQR_FN(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_w, wrapper_z, &iz, &jz,
                            descz, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHSEQR_LABEL " invalid compz info");
        phseqr_assert_array_eq(wrapper_h, direct_h, 1, SCALAPACK_PHSEQR_LABEL " invalid compz h");
        phseqr_assert_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PHSEQR_LABEL " invalid compz w");
        phseqr_assert_array_eq(wrapper_z, direct_z, 1, SCALAPACK_PHSEQR_LABEL " invalid compz z");
        phseqr_assert_array_eq(wrapper_work, direct_work, 1, SCALAPACK_PHSEQR_LABEL " invalid compz work");
    }
}

static void test_singleton_matrix_matches_direct(void) {
    TEST_CASE(SCALAPACK_PHSEQR_LABEL ": singleton matrix matches direct call");

    {
        char job = 'S';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 1;
        int ldz = 1;
        int lwork = 4;
        int info_direct = 0;
        int info_wrapper = 0;
        int ih = 45;
        int jh = 50;
        int iz = 55;
        int jz = 60;
        int desch[9];
        int descz[9];
        SCALAPACK_PHSEQR_TYPE direct_h[1] = {SCALAPACK_PHSEQR_VALUE(3.0, -2.0)};
        SCALAPACK_PHSEQR_TYPE wrapper_h[1];
        SCALAPACK_PHSEQR_TYPE direct_w[1] = {0};
        SCALAPACK_PHSEQR_TYPE wrapper_w[1] = {0};
        SCALAPACK_PHSEQR_TYPE direct_z[1] = {SCALAPACK_PHSEQR_VALUE(5.0, 0.0)};
        SCALAPACK_PHSEQR_TYPE wrapper_z[1] = {SCALAPACK_PHSEQR_VALUE(5.0, 0.0)};
        SCALAPACK_PHSEQR_TYPE direct_work[4] = {0};
        SCALAPACK_PHSEQR_TYPE wrapper_work[4] = {0};

        phseqr_fill_desc(desch, 500);
        phseqr_fill_desc(descz, 600);
        memcpy(wrapper_h, direct_h, sizeof(direct_h));

        SCALAPACK_PHSEQR_DIRECT_FN(&job, &compz, &n, &ilo, &ihi, direct_h, &ldh, direct_w, direct_z, &ldz, direct_work,
                                   &lwork, &info_direct);
        SCALAPACK_PHSEQR_FN(&job, &compz, &n, &ilo, &ihi, wrapper_h, &ih, &jh, desch, wrapper_w, wrapper_z, &iz, &jz,
                            descz, wrapper_work, &lwork, &info_wrapper);

        ASSERT_EQ_INT(info_wrapper, info_direct, SCALAPACK_PHSEQR_LABEL " singleton info");
        phseqr_assert_array_eq(wrapper_h, direct_h, 1, SCALAPACK_PHSEQR_LABEL " singleton h");
        phseqr_assert_array_eq(wrapper_w, direct_w, 1, SCALAPACK_PHSEQR_LABEL " singleton w");
        phseqr_assert_array_eq(wrapper_z, direct_z, 1, SCALAPACK_PHSEQR_LABEL " singleton z");
    }
}

int main(void) {
    reset_test_stats();
    test_schur_vectors_match_direct_and_ignore_offsets();
    test_eigenvalues_only_match_direct();
    test_workspace_query_matches_direct();
    test_invalid_compz_matches_direct();
    test_singleton_matrix_matches_direct();
    print_test_summary(SCALAPACK_PHSEQR_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
