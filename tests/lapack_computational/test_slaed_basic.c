/* Test for slaed_ live behavior */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaed_(int *icompq, int *qsiz, int *n, float *d, float *e, float *q, int *ldq, float *indxq, float *rho,
                   int *cutpnt, float *z, float *dlamda, float *w, int *indx, int *indxp, int *coltyp, int *info);

static void test_slaed_rejects_negative_n(void) {
    int icompq = 0;
    int qsiz = 0;
    int n = -1;
    float d[1] = {1.0F};
    float e[1] = {2.0F};
    float q[1] = {3.0F};
    int ldq = 1;
    float indxq[1] = {4.0F};
    float rho = 5.0F;
    int cutpnt = 0;
    float z[1] = {6.0F};
    float dlamda[1] = {7.0F};
    float w[1] = {8.0F};
    int indx = 9;
    int indxp = 10;
    int coltyp = 11;
    int info = 0;

    slaed_(&icompq, &qsiz, &n, d, e, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, w, &indx, &indxp, &coltyp, &info);

    ASSERT_EQ_INT(info, -3, "slaed_ negative n info");
}

static void test_slaed_rejects_short_ldq(void) {
    int icompq = 1;
    int qsiz = 3;
    int n = 2;
    float d[2] = {1.0F, 2.0F};
    float e[1] = {3.0F};
    float q[2] = {4.0F, 5.0F};
    int ldq = 1;
    float indxq[2] = {6.0F, 7.0F};
    float rho = 8.0F;
    int cutpnt = 1;
    float z[2] = {9.0F, 10.0F};
    float dlamda[2] = {11.0F, 12.0F};
    float w[2] = {13.0F, 14.0F};
    int indx = 15;
    int indxp = 16;
    int coltyp = 17;
    int info = 0;

    slaed_(&icompq, &qsiz, &n, d, e, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, w, &indx, &indxp, &coltyp, &info);

    ASSERT_EQ_INT(info, -7, "slaed_ short ldq info");
}

static void test_slaed_zero_size_sets_rho_and_preserves_arrays(void) {
    int icompq = 0;
    int qsiz = 0;
    int n = 0;
    float d[1] = {1.0F};
    float e[1] = {2.0F};
    float q[1] = {3.0F};
    int ldq = 0;
    float indxq[1] = {4.0F};
    float rho = 5.0F;
    int cutpnt = 0;
    float z[1] = {6.0F};
    float dlamda[2] = {7.0F, 8.0F};
    float w[2] = {9.0F, 10.0F};
    int indx = 11;
    int indxp = 12;
    int coltyp = 13;
    int info = -1;

    slaed_(&icompq, &qsiz, &n, d, e, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, w, &indx, &indxp, &coltyp, &info);

    ASSERT_EQ_INT(info, 0, "slaed_ zero-size info");
    ASSERT_EQ_FLT(rho, 0.0F, 0.0F, "slaed_ zero-size rho");
    ASSERT_EQ_FLT(dlamda[0], 7.0F, 0.0F, "slaed_ zero-size preserves dlamda[0]");
    ASSERT_EQ_FLT(dlamda[1], 8.0F, 0.0F, "slaed_ zero-size preserves dlamda[1]");
    ASSERT_EQ_FLT(w[0], 9.0F, 0.0F, "slaed_ zero-size preserves w[0]");
    ASSERT_EQ_FLT(w[1], 10.0F, 0.0F, "slaed_ zero-size preserves w[1]");
}

static void test_slaed_copies_d_into_dlamda_and_zeroes_w(void) {
    int icompq = 1;
    int qsiz = 4;
    int n = 3;
    float d[3] = {4.0F, -2.5F, 7.25F};
    float e[2] = {1.0F, 2.0F};
    float q[9] = {
        1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F,
    };
    int ldq = 3;
    float indxq[3] = {3.0F, 1.0F, 2.0F};
    float rho = -9.0F;
    int cutpnt = 1;
    float z[3] = {5.0F, 6.0F, 7.0F};
    float dlamda[4] = {99.0F, 98.0F, 97.0F, 96.0F};
    float w[4] = {95.0F, 94.0F, 93.0F, 92.0F};
    int indx[3] = {8, 9, 10};
    int indxp[3] = {11, 12, 13};
    int coltyp[3] = {14, 15, 16};
    int info = -1;

    slaed_(&icompq, &qsiz, &n, d, e, q, &ldq, indxq, &rho, &cutpnt, z, dlamda, w, indx, indxp, coltyp, &info);

    ASSERT_EQ_INT(info, 0, "slaed_ valid info");
    ASSERT_EQ_FLT(rho, 0.0F, 0.0F, "slaed_ valid rho");
    ASSERT_EQ_FLT(dlamda[0], 4.0F, 0.0F, "slaed_ valid dlamda[0]");
    ASSERT_EQ_FLT(dlamda[1], -2.5F, 0.0F, "slaed_ valid dlamda[1]");
    ASSERT_EQ_FLT(dlamda[2], 7.25F, 0.0F, "slaed_ valid dlamda[2]");
    ASSERT_EQ_FLT(dlamda[3], 96.0F, 0.0F, "slaed_ valid preserves dlamda tail");
    ASSERT_EQ_FLT(w[0], 0.0F, 0.0F, "slaed_ valid w[0]");
    ASSERT_EQ_FLT(w[1], 0.0F, 0.0F, "slaed_ valid w[1]");
    ASSERT_EQ_FLT(w[2], 0.0F, 0.0F, "slaed_ valid w[2]");
    ASSERT_EQ_FLT(w[3], 92.0F, 0.0F, "slaed_ valid preserves w tail");
}

static void test_slaed_basic(void) {
    TEST_SUITE("slaed_ basic");

    TEST_CASE("rejects negative n");
    test_slaed_rejects_negative_n();

    TEST_CASE("rejects ldz smaller than n");
    test_slaed_rejects_short_ldq();

    TEST_CASE("zero size preserves arrays and clears rho");
    test_slaed_zero_size_sets_rho_and_preserves_arrays();

    TEST_CASE("valid input copies d into dlamda and zeroes w");
    test_slaed_copies_d_into_dlamda_and_zeroes_w();
}

int main(void) {
    srand(42);
    test_slaed_basic();
    print_test_summary("slaed_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
