#include "../test_common.h"

extern void pzgeequ_(int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
                     double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

static void assert_pzgeequ_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGEEQU_LABEL "pzgeequ"
#define SCALAPACK_PGEEQU_TYPE double _Complex
#define SCALAPACK_PGEEQU_REAL_TYPE double
#define SCALAPACK_PGEEQU_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGEEQU_REAL_VALUE(value) value
#define SCALAPACK_PGEEQU_ASSERT_EQ(actual, expected, label) assert_pzgeequ_eq((actual), (expected), (label))
#define SCALAPACK_PGEEQU_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGEEQU_CALL(m, n, a, ia, ja, desca, r, c, rowcnd, colcnd, amax, info) \
    pzgeequ_((m), (n), (a), (ia), (ja), (desca), (r), (c), (rowcnd), (colcnd), (amax), (info))

#include "scalapack_pgeequ_test_template.h"
