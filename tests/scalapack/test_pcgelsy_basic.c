#include "../test_common.h"

typedef struct {
    float real;
    float imag;
} pcgelsy_complex_t;

extern void pcgelsy_(int *m, int *n, int *nrhs, pcgelsy_complex_t *a, int *ia, int *ja, int *desca,
                     pcgelsy_complex_t *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank,
                     pcgelsy_complex_t *work, int *lwork, float *rwork, int *info);

static pcgelsy_complex_t make_pcgelsy_value(double real_part, double imag_part) {
    pcgelsy_complex_t value;

    value.real = (float)real_part;
    value.imag = (float)imag_part;
    return value;
}

static void assert_pcgelsy_eq(pcgelsy_complex_t actual, pcgelsy_complex_t expected, float tolerance) {
    ASSERT_EQ_FLT(actual.real, expected.real, tolerance, "pcgelsy real component mismatch");
    ASSERT_EQ_FLT(actual.imag, expected.imag, tolerance, "pcgelsy imaginary component mismatch");
}

#define PGELSY_LABEL "pcgelsy"
#define PGELSY_TYPE pcgelsy_complex_t
#define PGELSY_REAL_TYPE float
#define PGELSY_CALL pcgelsy_
#define PGELSY_VALUE(real_part, imag_part) make_pcgelsy_value((real_part), (imag_part))
#define PGELSY_QUERY_VALUE(buffer) ((buffer)[0].real)
#define PGELSY_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_pcgelsy_eq((actual), (expected), (float)(tolerance))

#include "pgelsy_complex_test_template.h"

int main(void) {
    PGELSY_RUN_COMPLEX_TESTS();
    print_test_summary("pcgelsy");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
