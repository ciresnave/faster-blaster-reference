#include "../test_common.h"

typedef struct {
    float real;
    float imag;
} pcgelss_complex_t;

extern void pcgelss_(int *m, int *n, int *nrhs, pcgelss_complex_t *a, int *ia, int *ja, int *desca,
                     pcgelss_complex_t *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank,
                     pcgelss_complex_t *work, int *lwork, float *rwork, int *info);

static pcgelss_complex_t make_pcgelss_value(double real_part, double imag_part) {
    pcgelss_complex_t value;

    value.real = (float)real_part;
    value.imag = (float)imag_part;
    return value;
}

static void assert_pcgelss_eq(pcgelss_complex_t actual, pcgelss_complex_t expected, float tolerance) {
    ASSERT_EQ_FLT(actual.real, expected.real, tolerance, "pcgelss real component mismatch");
    ASSERT_EQ_FLT(actual.imag, expected.imag, tolerance, "pcgelss imaginary component mismatch");
}

#define PGELSS_LABEL "pcgelss"
#define PGELSS_TYPE pcgelss_complex_t
#define PGELSS_REAL_TYPE float
#define PGELSS_CALL pcgelss_
#define PGELSS_VALUE(real_part, imag_part) make_pcgelss_value((real_part), (imag_part))
#define PGELSS_QUERY_VALUE(buffer) ((buffer)[0].real)
#define PGELSS_ASSERT_REAL_EQ(actual, expected, tolerance) ASSERT_EQ_FLT((actual), (expected), (tolerance), (PGELSS_LABEL " real result mismatch"))
#define PGELSS_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_pcgelss_eq((actual), (expected), (float)(tolerance))

#include "pgelss_complex_test_template.h"

int main(void) {
    PGELSS_RUN_COMPLEX_TESTS();
    print_test_summary("pcgelss");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
