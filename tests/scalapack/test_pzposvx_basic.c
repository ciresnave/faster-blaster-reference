#include "../test_common.h"

extern void pzposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                     double _Complex *a, int *ia, int *ja, int *desca,
                     double _Complex *af, int *iaf, int *jaf, int *descaf,
                     char *equed, double *s,
                     double _Complex *b, int *ib, int *jb, int *descb,
                     double _Complex *x, int *ix, int *jx, int *descx,
                     double *rcond, double *ferr, double *berr,
                     double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);

static void assert_pzposvx_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PPOSVX_FN pzposvx_
#define SCALAPACK_PPOSVX_LABEL "pzposvx"
#define SCALAPACK_PPOSVX_TYPE double _Complex
#define SCALAPACK_PPOSVX_REAL_TYPE double
#define SCALAPACK_PPOSVX_WORK_TYPE double _Complex
#define SCALAPACK_PPOSVX_AUX_TYPE double
#define SCALAPACK_PPOSVX_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PPOSVX_ASSERT_EQ(actual, expected, label) assert_pzposvx_eq((actual), (expected), (label))
#define SCALAPACK_PPOSVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PPOSVX_CALL(...) pzposvx_(__VA_ARGS__)

#include "scalapack_pposvx_test_template.h"