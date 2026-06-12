/* Test for clags2_ - 2x2 unitary matrices for generalized SVD (complex single) */
#define _USE_MATH_DEFINES
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void clags2_(int *upper, float *a1, float _Complex *a2, float *a3, float *b1, float _Complex *b2, float *b3,
                    float *csu, float _Complex *snu, float *csv, float _Complex *snv, float *csq, float _Complex *snq);

#define TOL 1e-5f

static float _Complex make_cmplx(float re, float im) {
    float _Complex z;
    __real__ z = re;
    __imag__ z = im;
    return z;
}

static void check_unitary(float cs, float _Complex sn, const char *name) {
    float norm = cs * cs + crealf(sn) * crealf(sn) + cimagf(sn) * cimagf(sn);
    ASSERT_EQ_FLT(norm, 1.0f, TOL, name);
}

static void assert_parallel_rows(float _Complex left0, float _Complex left1, float _Complex right0,
                                 float _Complex right1, const char *label) {
    float determinant = cabsf(left0 * right1 - left1 * right0);
    char msg[128];

    snprintf(msg, sizeof(msg), "%s: rows stay parallel", label);
    ASSERT_EQ_FLT(determinant, 0.0f, TOL, msg);
}

/*
 * For upper triangular:
 *   A = [a1  a2]     B = [b1  b2]
 *       [ 0  a3]         [ 0  b3]
 *
 * U^H*A*Q should have (0,1) entry = 0
 * V^H*B*Q should have (0,1) entry = 0
 *
 * U = [csu   snu]   Q = [csq   snq]   (unitary: cs real, sn complex)
 *     [-conj(snu)  csu]     [-conj(snq)  csq]
 *
 * (U^H * A)(0,:) = [conj(csu)*a1, conj(csu)*a2 + conj(snu)*a3]
 *   since csu is real: = [csu*a1, csu*a2 + conj(snu)*a3]
 * ((U^H*A)*Q)(0,1) = csu*a1*snq + (csu*a2 + conj(snu)*a3)*csq
 */
static void verify_upper(float a1, float _Complex a2, float a3, float b1, float _Complex b2, float b3, float csu,
                         float _Complex snu, float csv, float _Complex snv, float csq, float _Complex snq,
                         const char *label) {
    float _Complex snu_conj = conjf(snu);
    float _Complex snv_conj = conjf(snv);
    float _Complex snq_conj = conjf(snq);
    /* (U^H*A*Q)(0,1): U^H row 0 = [csu, -snu] */
    float _Complex ua00 = csu * a1;
    float _Complex ua01 = csu * a2 - snu * a3;
    float _Complex r01 = ua00 * snq + ua01 * csq;
    float _Complex ua10 = snu_conj * a1;
    float _Complex ua11 = snu_conj * a2 + csu * a3;
    float _Complex r10 = ua10 * csq - ua11 * snq_conj;
    float _Complex r11 = ua10 * snq + ua11 * csq;

    /* (V^H*B*Q)(0,1): V^H row 0 = [csv, -snv] */
    float _Complex vb00 = csv * b1;
    float _Complex vb01 = csv * b2 - snv * b3;
    float _Complex s01 = vb00 * snq + vb01 * csq;
    float _Complex vb10 = snv_conj * b1;
    float _Complex vb11 = snv_conj * b2 + csv * b3;
    float _Complex s10 = vb10 * csq - vb11 * snq_conj;
    float _Complex s11 = vb10 * snq + vb11 * csq;

    char msg[128];
    snprintf(msg, sizeof(msg), "%s: |(U^H*A*Q)(0,1)| ~ 0", label);
    ASSERT_EQ_FLT(cabsf(r01), 0.0f, TOL, msg);
    snprintf(msg, sizeof(msg), "%s: |(V^H*B*Q)(0,1)| ~ 0", label);
    ASSERT_EQ_FLT(cabsf(s01), 0.0f, TOL, msg);
    assert_parallel_rows(r10, r11, s10, s11, label);
}

static void verify_lower(float a1, float _Complex a2, float a3, float b1, float _Complex b2, float b3, float csu,
                         float _Complex snu, float csv, float _Complex snv, float csq, float _Complex snq,
                         const char *label) {
    float _Complex ua00 = csu * a1 - snu * a2;
    float _Complex ua01 = -snu * a3;
    float _Complex snq_conj = conjf(snq);

    /* (U^H*A*Q)(1,0): U^H row 1 = [conj(snu), csu] */
    float _Complex ua10 = conjf(snu) * a1 + csu * a2;
    float _Complex ua11 = csu * a3;
    float _Complex r00 = ua00 * csq - ua01 * snq_conj;
    float _Complex r01 = ua00 * snq + ua01 * csq;
    float _Complex r10 = ua10 * csq - ua11 * snq_conj;

    /* (V^H*B*Q)(1,0) */
    float _Complex vb00 = csv * b1 - snv * b2;
    float _Complex vb01 = -snv * b3;
    float _Complex vb10 = conjf(snv) * b1 + csv * b2;
    float _Complex vb11 = csv * b3;
    float _Complex s00 = vb00 * csq - vb01 * snq_conj;
    float _Complex s01 = vb00 * snq + vb01 * csq;
    float _Complex s10 = vb10 * csq - vb11 * snq_conj;

    char msg[128];
    snprintf(msg, sizeof(msg), "%s: |(U^H*A*Q)(1,0)| ~ 0", label);
    ASSERT_EQ_FLT(cabsf(r10), 0.0f, TOL, msg);
    snprintf(msg, sizeof(msg), "%s: |(V^H*B*Q)(1,0)| ~ 0", label);
    ASSERT_EQ_FLT(cabsf(s10), 0.0f, TOL, msg);
    assert_parallel_rows(r00, r01, s00, s01, label);
}

static void test_transposed_layout_pair(void) {
    TEST_CASE("Transposed layout: upper and lower forms of the same complex pencil");
    int upper = 1;
    int lower = 0;
    float a1 = -1.5f, a3 = 2.5f;
    float _Complex a2 = make_cmplx(0.75f, -0.5f);
    float b1 = 0.5f, b3 = 3.0f;
    float _Complex b2 = make_cmplx(-1.25f, 0.25f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    float t_csu, t_csv, t_csq;
    float _Complex t_snu, t_snv, t_snq;

    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper transposed layout)");
    check_unitary(csv, snv, "V unitary (upper transposed layout)");
    check_unitary(csq, snq, "Q unitary (upper transposed layout)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper transposed layout");

    clags2_(&lower, &a1, &a2, &a3, &b1, &b2, &b3, &t_csu, &t_snu, &t_csv, &t_snv, &t_csq, &t_snq);
    check_unitary(t_csu, t_snu, "U unitary (lower transposed layout)");
    check_unitary(t_csv, t_snv, "V unitary (lower transposed layout)");
    check_unitary(t_csq, t_snq, "Q unitary (lower transposed layout)");
    verify_lower(a1, a2, a3, b1, b2, b3, t_csu, t_snu, t_csv, t_snv, t_csq, t_snq, "lower transposed layout");
}

static void test_upper_identity(void) {
    TEST_CASE("Upper: identity-like A and B");
    int upper = 1;
    float a1 = 1.0f, a3 = 1.0f;
    float _Complex a2 = make_cmplx(0.0f, 0.0f);
    float b1 = 1.0f, b3 = 1.0f;
    float _Complex b2 = make_cmplx(0.0f, 0.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper identity)");
    check_unitary(csv, snv, "V unitary (upper identity)");
    check_unitary(csq, snq, "Q unitary (upper identity)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper identity");
}

static void test_upper_diagonal(void) {
    TEST_CASE("Upper: diagonal with different values");
    int upper = 1;
    float a1 = 3.0f, a3 = 2.0f;
    float _Complex a2 = make_cmplx(0.0f, 0.0f);
    float b1 = 1.0f, b3 = 4.0f;
    float _Complex b2 = make_cmplx(0.0f, 0.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper diag)");
    check_unitary(csv, snv, "V unitary (upper diag)");
    check_unitary(csq, snq, "Q unitary (upper diag)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper diag");
}

static void test_upper_real_offdiag(void) {
    TEST_CASE("Upper: real off-diagonal");
    int upper = 1;
    float a1 = 2.0f, a3 = 3.0f;
    float _Complex a2 = make_cmplx(1.5f, 0.0f);
    float b1 = 1.0f, b3 = 2.0f;
    float _Complex b2 = make_cmplx(0.5f, 0.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper real offdiag)");
    check_unitary(csv, snv, "V unitary (upper real offdiag)");
    check_unitary(csq, snq, "Q unitary (upper real offdiag)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper real offdiag");
}

static void test_upper_complex_offdiag(void) {
    TEST_CASE("Upper: complex off-diagonal");
    int upper = 1;
    float a1 = 2.0f, a3 = 3.0f;
    float _Complex a2 = make_cmplx(1.0f, 2.0f);
    float b1 = 1.0f, b3 = 2.0f;
    float _Complex b2 = make_cmplx(0.5f, -1.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper complex)");
    check_unitary(csv, snv, "V unitary (upper complex)");
    check_unitary(csq, snq, "Q unitary (upper complex)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper complex");
}

static void test_upper_large_offdiag(void) {
    TEST_CASE("Upper: large complex off-diagonal");
    int upper = 1;
    float a1 = 1.0f, a3 = 1.0f;
    float _Complex a2 = make_cmplx(50.0f, 50.0f);
    float b1 = 1.0f, b3 = 1.0f;
    float _Complex b2 = make_cmplx(25.0f, -25.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper large)");
    check_unitary(csv, snv, "V unitary (upper large)");
    check_unitary(csq, snq, "Q unitary (upper large)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper large");
}

static void test_lower_identity(void) {
    TEST_CASE("Lower: identity-like A and B");
    int upper = 0;
    float a1 = 1.0f, a3 = 1.0f;
    float _Complex a2 = make_cmplx(0.0f, 0.0f);
    float b1 = 1.0f, b3 = 1.0f;
    float _Complex b2 = make_cmplx(0.0f, 0.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (lower identity)");
    check_unitary(csv, snv, "V unitary (lower identity)");
    check_unitary(csq, snq, "Q unitary (lower identity)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower identity");
}

static void test_lower_real_offdiag(void) {
    TEST_CASE("Lower: real off-diagonal");
    int upper = 0;
    float a1 = 2.0f, a3 = 3.0f;
    float _Complex a2 = make_cmplx(1.5f, 0.0f);
    float b1 = 1.0f, b3 = 2.0f;
    float _Complex b2 = make_cmplx(0.5f, 0.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (lower real offdiag)");
    check_unitary(csv, snv, "V unitary (lower real offdiag)");
    check_unitary(csq, snq, "Q unitary (lower real offdiag)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower real offdiag");
}

static void test_lower_complex_offdiag(void) {
    TEST_CASE("Lower: complex off-diagonal");
    int upper = 0;
    float a1 = 2.0f, a3 = 3.0f;
    float _Complex a2 = make_cmplx(1.0f, -2.0f);
    float b1 = 1.0f, b3 = 2.0f;
    float _Complex b2 = make_cmplx(-0.5f, 1.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (lower complex)");
    check_unitary(csv, snv, "V unitary (lower complex)");
    check_unitary(csq, snq, "Q unitary (lower complex)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower complex");
}

static void test_upper_negative_diag(void) {
    TEST_CASE("Upper: negative diagonal elements");
    int upper = 1;
    float a1 = -2.0f, a3 = -3.0f;
    float _Complex a2 = make_cmplx(1.0f, 0.5f);
    float b1 = -1.0f, b3 = 4.0f;
    float _Complex b2 = make_cmplx(-0.5f, 0.0f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (upper negative)");
    check_unitary(csv, snv, "V unitary (upper negative)");
    check_unitary(csq, snq, "Q unitary (upper negative)");
    verify_upper(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "upper negative");
}

static void test_lower_asymmetric(void) {
    TEST_CASE("Lower: asymmetric A and B");
    int upper = 0;
    float a1 = 5.0f, a3 = 0.01f;
    float _Complex a2 = make_cmplx(0.1f, -0.1f);
    float b1 = 0.01f, b3 = 5.0f;
    float _Complex b2 = make_cmplx(0.1f, 0.1f);
    float csu, csv, csq;
    float _Complex snu, snv, snq;
    clags2_(&upper, &a1, &a2, &a3, &b1, &b2, &b3, &csu, &snu, &csv, &snv, &csq, &snq);
    check_unitary(csu, snu, "U unitary (lower asymmetric)");
    check_unitary(csv, snv, "V unitary (lower asymmetric)");
    check_unitary(csq, snq, "Q unitary (lower asymmetric)");
    verify_lower(a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq, "lower asymmetric");
}

int main(void) {
    srand(42);
    TEST_SUITE("clags2_ basic");
    test_upper_identity();
    test_upper_diagonal();
    test_upper_real_offdiag();
    test_upper_complex_offdiag();
    test_upper_large_offdiag();
    test_lower_identity();
    test_lower_real_offdiag();
    test_lower_complex_offdiag();
    test_upper_negative_diag();
    test_lower_asymmetric();
    test_transposed_layout_pair();
    print_test_summary("clags2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
