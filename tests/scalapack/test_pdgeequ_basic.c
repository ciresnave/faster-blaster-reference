#include "../test_common.h"

extern void pdgeequ_(int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                     double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

static void assert_pdgeequ_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PGEEQU_LABEL "pdgeequ"
#define SCALAPACK_PGEEQU_TYPE double
#define SCALAPACK_PGEEQU_REAL_TYPE double
#define SCALAPACK_PGEEQU_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGEEQU_REAL_VALUE(value) value
#define SCALAPACK_PGEEQU_ASSERT_EQ(actual, expected, label) assert_pdgeequ_eq((actual), (expected), (label))
#define SCALAPACK_PGEEQU_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGEEQU_CALL(m, n, a, ia, ja, desca, r, c, rowcnd, colcnd, amax, info) \
    pdgeequ_((m), (n), (a), (ia), (ja), (desca), (r), (c), (rowcnd), (colcnd), (amax), (info))

#include "scalapack_pgeequ_test_template.h"
