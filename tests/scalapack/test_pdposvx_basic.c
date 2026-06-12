#include "../test_common.h"

extern void pdposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                     double *a, int *ia, int *ja, int *desca,
                     double *af, int *iaf, int *jaf, int *descaf,
                     char *equed, double *s,
                     double *b, int *ib, int *jb, int *descb,
                     double *x, int *ix, int *jx, int *descx,
                     double *rcond, double *ferr, double *berr,
                     double *work, int *lwork, int *iwork, int *liwork, int *info);

static void assert_pdposvx_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPOSVX_FN pdposvx_
#define SCALAPACK_PPOSVX_LABEL "pdposvx"
#define SCALAPACK_PPOSVX_TYPE double
#define SCALAPACK_PPOSVX_REAL_TYPE double
#define SCALAPACK_PPOSVX_WORK_TYPE double
#define SCALAPACK_PPOSVX_AUX_TYPE int
#define SCALAPACK_PPOSVX_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOSVX_ASSERT_EQ(actual, expected, label) assert_pdposvx_eq((actual), (expected), (label))
#define SCALAPACK_PPOSVX_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PPOSVX_CALL(...) pdposvx_(__VA_ARGS__)

#include "scalapack_pposvx_test_template.h"