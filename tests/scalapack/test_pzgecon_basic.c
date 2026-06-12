#include "../test_common.h"

extern void pzgecon_(const char *norm, int *n,
                     const double _Complex *a, int *ia, int *ja, int *desca,
                     double *anorm, double *rcond,
                     double _Complex *work, int *lwork, double *rwork, int *info);

static void assert_pzgecon_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGECON_LABEL "pzgecon"
#define SCALAPACK_PGECON_TYPE double _Complex
#define SCALAPACK_PGECON_WORK_TYPE double _Complex
#define SCALAPACK_PGECON_AUX_TYPE double
#define SCALAPACK_PGECON_REAL_TYPE double
#define SCALAPACK_PGECON_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGECON_REAL_VALUE(value) ((double)(value))
#define SCALAPACK_PGECON_ASSERT_EQ(actual, expected, label) assert_pzgecon_eq((actual), (expected), (label))
#define SCALAPACK_PGECON_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGECON_CALL(norm, n, a, ia, ja, desca, anorm, rcond, work, lwork, aux, laux, info) \
    pzgecon_((norm), (n), (a), (ia), (ja), (desca), (anorm), (rcond), (work), (lwork), (aux), (info))

#include "scalapack_pgecon_test_template.h"
