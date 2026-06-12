/* Test for slags2_ - 2x2 orthogonal matrices for generalized SVD (single precision) */
#define _USE_MATH_DEFINES
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void slags2_(int *upper, float *a1, float *a2, float *a3, float *b1, float *b2, float *b3, float *csu,
                    float *snu, float *csv, float *snv, float *csq, float *snq);

#define TOL 1e-5f

static void check_orthogonal(float cs, float sn, const char *name) {
    float norm = cs * cs + sn * sn;
    ASSERT_EQ_FLT(norm, 1.0f, TOL, name);
}

static void assert_parallel_rows(float left0, float left1, float right0, float right1, const char *label) {
    float determinant = left0 * right1 - left1 * right0;
    char msg[128];

    snprintf(msg, sizeof(msg), "%s: rows stay parallel", label);
    ASSERT_EQ_FLT(determinant, 0.0f, TOL, msg);
}

/* For upper triangular A=(a1 a2; 0 a3), verify (U^T*A*Q)(1,2)=0 and (V^T*B*Q)(1,2)=0 */
static void verify_upper(float a1, float a2, float a3, float b1, float b2, float b3, float csu, float snu, float csv,
                         float snv, float csq, float snq, const char *label) {
    /* U^T * A: row0 = (csu*a1, csu*a2 - snu*a3) */
    float ua00 = csu * a1;
    float ua01 = csu * a2 - snu * a3;
    /* (U^T*A)*Q: element (0,1) = ua00*snq + ua01*csq */
    float r01 = ua00 * snq + ua01 * csq;

    float vb00 = csv * b1;
    float vb01 = csv * b2 - snv * b3;
    float s01 = vb00 * snq + vb01 * csq;

    char msg[128];
    float ua10 = snu * a1;
    float ua11 = snu * a2 + csu * a3;
    float r10 = ua10 * csq - ua11 * snq;
    float r11 = ua10 * snq + ua11 * csq;
    float vb10 = snv * b1;
    float vb11 = snv * b2 + csv * b3;
    float s10 = vb10 * csq - vb11 * snq;
    float s11 = vb10 * snq + vb11 * csq;

    snprintf(msg, sizeof(msg), "%s: (U^T*A*Q)(0,1) ~ 0", label);
    ASSERT_EQ_FLT(r01, 0.0f, TOL, msg);
    snprintf(msg, sizeof(msg), "%s: (V^T*B*Q)(0,1) ~ 0", label);
    ASSERT_EQ_FLT(s01, 0.0f, TOL, msg);
    assert_parallel_rows(r10, r11, s10, s11, label);
}

/* For lower triangular A=(a1 0; a2 a3), verify (U^T*A*Q)(1,0)=0 and (V^T*B*Q)(1,0)=0 */
static void verify_lower(float a1, float a2, float a3, float b1, float b2, float b3, float csu, float snu, float csv,
                         float snv, float csq, float snq, const char *label) {
    float ua00 = csu * a1 - snu * a2;
    float ua01 = -snu * a3;
    /* U^T * A (lower: A=(a1 0; a2 a3)): row1 = (snu*a1+csu*a2, csu*a3) */
    float ua10 = snu * a1 + csu * a2;
    float ua11 = csu * a3;
    /* (U^T*A)*Q: element (1,0) = ua10*csq - ua11*snq */
    float r10 = ua10 * csq - ua11 * snq;
    float r00 = ua00 * csq - ua01 * snq;
    float r01 = ua00 * snq + ua01 * csq;

    float vb00 = csv * b1 - snv * b2;
    float vb01 = -snv * b3;
    float vb10 = snv * b1 + csv * b2;
    float vb11 = csv * b3;
    float s10 = vb10 * csq - vb11 * snq;
    float s00 = vb00 * csq - vb01 * snq;
    float s01 = vb00 * snq + vb01 * csq;

    char msg[128];
    snprintf(msg, sizeof(msg), "%s: (U^T*A*Q)(1,0) ~ 0", label);
    ASSERT_EQ_FLT(r10, 0.0f, TOL, msg);
    snprintf(msg, sizeof(msg), "%s: (V^T*B*Q)(1,0) ~ 0", label);
    ASSERT_EQ_FLT(s10, 0.0f, TOL, msg);
    assert_parallel_rows(r00, r01, s00, s01, label);
}

static void test_transposed_layout_pair(void) {
    TEST_CASE("Transposed layout: upper and lower forms of the same pencil");
    int upper = 1;
    int lower = 0;
    float a1 = -1.5f, a2 = 0.75f, a3 = 2.5f;
    float b1 = 0.5f, b2 = -1.25f, b3 = 3.0f;
    float csu, snu, csv, snv, csq, snq;
    float t_csu, t_snu, t_csv, t_snv, t_csq, t_snq;

    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper transposed layout)");
    check_orthogonal(csv, snv, "V orthogonal (upper transposed layout)");
    check_orthogonal(csq, snq, "Q orthogonal (upper transposed layout)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper transposed layout");

    slags2_(&lower, &a1, &a2, &a3, &b1, &b2, &b3, &t_csu, &t_snu, &t_csv, &t_snv, &t_csq, &t_snq);
    check_orthogonal(t_csu, t_snu, "U orthogonal (lower transposed layout)");
    check_orthogonal(t_csv, t_snv, "V orthogonal (lower transposed layout)");
    check_orthogonal(t_csq, t_snq, "Q orthogonal (lower transposed layout)");
    verify_lower(a1, a2, a3, b1, b2, b3, t_csu, t_snu, t_csv, t_snv, t_csq, t_snq, "lower transposed layout");
}

static void test_upper_identity(void) {
    TEST_CASE("Upper: identity-like A and B");
    int upper = 1;
    float a1 = 1.0f, a2 = 0.0f, a3 = 1.0f;
    float b1 = 1.0f, b2 = 0.0f, b3 = 1.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper identity)");
    check_orthogonal(csv, snv, "V orthogonal (upper identity)");
    check_orthogonal(csq, snq, "Q orthogonal (upper identity)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper identity");
}

static void test_upper_diagonal(void) {
    TEST_CASE("Upper: diagonal with different values");
    int upper = 1;
    float a1 = 3.0f, a2 = 0.0f, a3 = 2.0f;
    float b1 = 1.0f, b2 = 0.0f, b3 = 4.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper diag)");
    check_orthogonal(csv, snv, "V orthogonal (upper diag)");
    check_orthogonal(csq, snq, "Q orthogonal (upper diag)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper diag");
}

static void test_upper_general(void) {
    TEST_CASE("Upper: general triangular");
    int upper = 1;
    float a1 = 2.0f, a2 = 1.5f, a3 = 3.0f;
    float b1 = 1.0f, b2 = 0.5f, b3 = 2.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper general)");
    check_orthogonal(csv, snv, "V orthogonal (upper general)");
    check_orthogonal(csq, snq, "Q orthogonal (upper general)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper general");
}

static void test_upper_large_offdiag(void) {
    TEST_CASE("Upper: large off-diagonal");
    int upper = 1;
    float a1 = 1.0f, a2 = 100.0f, a3 = 1.0f;
    float b1 = 1.0f, b2 = 50.0f, b3 = 1.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper large offdiag)");
    check_orthogonal(csv, snv, "V orthogonal (upper large offdiag)");
    check_orthogonal(csq, snq, "Q orthogonal (upper large offdiag)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper large offdiag");
}

static void test_lower_identity(void) {
    TEST_CASE("Lower: identity-like A and B");
    int upper = 0;
    float a1 = 1.0f, a2 = 0.0f, a3 = 1.0f;
    float b1 = 1.0f, b2 = 0.0f, b3 = 1.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (lower identity)");
    check_orthogonal(csv, snv, "V orthogonal (lower identity)");
    check_orthogonal(csq, snq, "Q orthogonal (lower identity)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower identity");
}

static void test_lower_general(void) {
    TEST_CASE("Lower: general triangular");
    int upper = 0;
    float a1 = 2.0f, a2 = 1.5f, a3 = 3.0f;
    float b1 = 1.0f, b2 = 0.5f, b3 = 2.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (lower general)");
    check_orthogonal(csv, snv, "V orthogonal (lower general)");
    check_orthogonal(csq, snq, "Q orthogonal (lower general)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower general");
}

static void test_lower_large_offdiag(void) {
    TEST_CASE("Lower: large off-diagonal");
    int upper = 0;
    float a1 = 1.0f, a2 = 100.0f, a3 = 1.0f;
    float b1 = 1.0f, b2 = 50.0f, b3 = 1.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (lower large offdiag)");
    check_orthogonal(csv, snv, "V orthogonal (lower large offdiag)");
    check_orthogonal(csq, snq, "Q orthogonal (lower large offdiag)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower large offdiag");
}

static void test_upper_negative(void) {
    TEST_CASE("Upper: negative diagonal elements");
    int upper = 1;
    float a1 = -2.0f, a2 = 1.0f, a3 = -3.0f;
    float b1 = -1.0f, b2 = -0.5f, b3 = 4.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper negative)");
    check_orthogonal(csv, snv, "V orthogonal (upper negative)");
    check_orthogonal(csq, snq, "Q orthogonal (upper negative)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper negative");
}

static void test_upper_small(void) {
    TEST_CASE("Upper: small values");
    int upper = 1;
    float a1 = 1e-6f, a2 = 1e-7f, a3 = 1e-6f;
    float b1 = 1e-6f, b2 = 0.0f, b3 = 1e-6f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (upper small)");
    check_orthogonal(csv, snv, "V orthogonal (upper small)");
    check_orthogonal(csq, snq, "Q orthogonal (upper small)");
}

static void test_lower_asymmetric(void) {
    TEST_CASE("Lower: asymmetric A and B");
    int upper = 0;
    float a1 = 5.0f, a2 = 0.1f, a3 = 0.01f;
    float b1 = 0.01f, b2 = 0.1f, b3 = 5.0f;
    float csu, snu, csv, snv, csq, snq;
    slags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_orthogonal(csu, snu, "U orthogonal (lower asymmetric)");
    check_orthogonal(csv, snv, "V orthogonal (lower asymmetric)");
    check_orthogonal(csq, snq, "Q orthogonal (lower asymmetric)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower asymmetric");
}

int main(void) {
    srand(42);
    TEST_SUITE("slags2_ basic");
    test_upper_identity();
    test_upper_diagonal();
    test_upper_general();
    test_upper_large_offdiag();
    test_lower_identity();
    test_lower_general();
    test_lower_large_offdiag();
    test_upper_negative();
    test_upper_small();
    test_lower_asymmetric();
    test_transposed_layout_pair();
    print_test_summary("slags2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
