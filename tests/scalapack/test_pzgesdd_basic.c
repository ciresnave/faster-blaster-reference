#include "../test_common.h"

typedef struct {
    double real;
    double imag;
} pzgesdd_complex_t;

extern void pzgesdd_(const char *jobz, int *m, int *n, pzgesdd_complex_t *a, int *ia, int *ja, int *desca, double *s,
                     pzgesdd_complex_t *u, int *iu, int *ju, int *descu, pzgesdd_complex_t *vt, int *ivt, int *jvt,
                     int *descvt, pzgesdd_complex_t *work, int *lwork, double *rwork, int *iwork, int *info);

static pzgesdd_complex_t make_pzgesdd_value(double real_part, double imag_part) {
    pzgesdd_complex_t value;

    value.real = real_part;
    value.imag = imag_part;
    return value;
}

#define PGESDD_LABEL "pzgesdd"
#define PGESDD_REAL_TYPE double
#define PGESDD_COMPLEX_TYPE pzgesdd_complex_t
#define PGESDD_CALL pzgesdd_
#define PGESDD_VALUE(real_part, imag_part) make_pzgesdd_value((real_part), (imag_part))
#define PGESDD_QUERY_VALUE(work_array) ((work_array)[0].real)
#define PGESDD_ASSERT_REAL_EQ(actual, expected, tol) ASSERT_EQ_DBL((actual), (expected), (tol), (PGESDD_LABEL " value mismatch"))

#include "pgesdd_complex_test_template.h"

int main(void) {
    PGESDD_RUN_COMPLEX_TESTS();
    print_test_summary("pzgesdd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}