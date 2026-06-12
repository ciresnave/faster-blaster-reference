#include "../test_common.h"

typedef struct {
    float real;
    float imag;
} pcgesdd_complex_t;

extern void pcgesdd_(const char *jobz, int *m, int *n, pcgesdd_complex_t *a, int *ia, int *ja, int *desca, float *s,
                     pcgesdd_complex_t *u, int *iu, int *ju, int *descu, pcgesdd_complex_t *vt, int *ivt, int *jvt,
                     int *descvt, pcgesdd_complex_t *work, int *lwork, float *rwork, int *iwork, int *info);

static pcgesdd_complex_t make_pcgesdd_value(double real_part, double imag_part) {
    pcgesdd_complex_t value;

    value.real = (float)real_part;
    value.imag = (float)imag_part;
    return value;
}

#define PGESDD_LABEL "pcgesdd"
#define PGESDD_REAL_TYPE float
#define PGESDD_COMPLEX_TYPE pcgesdd_complex_t
#define PGESDD_CALL pcgesdd_
#define PGESDD_VALUE(real_part, imag_part) make_pcgesdd_value((real_part), (imag_part))
#define PGESDD_QUERY_VALUE(work_array) ((work_array)[0].real)
#define PGESDD_ASSERT_REAL_EQ(actual, expected, tol) ASSERT_EQ_FLT((actual), (expected), (tol), (PGESDD_LABEL " value mismatch"))

#include "pgesdd_complex_test_template.h"

int main(void) {
    PGESDD_RUN_COMPLEX_TESTS();
    print_test_summary("pcgesdd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}