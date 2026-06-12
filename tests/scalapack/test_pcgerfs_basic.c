#include "../test_common.h"

typedef struct {
    float real;
    float imag;
} pcgerfs_complex_t;

extern void pcgerfs_(const char *trans, int *n, int *nrhs, const pcgerfs_complex_t *a, int *ia, int *ja, int *desca,
                     const pcgerfs_complex_t *af, int *iaf, int *jaf, int *descaf, int *ipiv,
                     const pcgerfs_complex_t *b, int *ib, int *jb, int *descb, pcgerfs_complex_t *x, int *ix,
                     int *jx, int *descx, float *ferr, float *berr, pcgerfs_complex_t *work, int *lwork,
                     float *rwork, int *iwork, int *liwork, int *info);

static pcgerfs_complex_t make_pcgerfs_value(double real_part, double imag_part) {
    pcgerfs_complex_t value;

    value.real = (float)real_part;
    value.imag = (float)imag_part;
    return value;
}

static void assert_pcgerfs_eq(pcgerfs_complex_t actual, pcgerfs_complex_t expected, float tolerance) {
    ASSERT_EQ_FLT(actual.real, expected.real, tolerance, "pcgerfs real component mismatch");
    ASSERT_EQ_FLT(actual.imag, expected.imag, tolerance, "pcgerfs imaginary component mismatch");
}

#define PGERFS_LABEL "pcgerfs"
#define PGERFS_TYPE pcgerfs_complex_t
#define PGERFS_REAL_TYPE float
#define PGERFS_CALL pcgerfs_
#define PGERFS_VALUE(real_part, imag_part) make_pcgerfs_value((real_part), (imag_part))
#define PGERFS_ASSERT_REAL_EQ(actual, expected, tolerance) ASSERT_EQ_FLT((actual), (expected), (tolerance), (PGERFS_LABEL " real result mismatch"))
#define PGERFS_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_pcgerfs_eq((actual), (expected), (float)(tolerance))

#include "pgerfs_complex_test_template.h"

int main(void) {
    PGERFS_RUN_COMPLEX_TESTS();
    print_test_summary("pcgerfs");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
