#include "../test_common.h"

extern void pdgesv_(int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv,
                    double *b, int *ib, int *jb, int *descb, int *info);

#define SCALAPACK_PGESV_LABEL "pdgesv"
#define SCALAPACK_PGESV_TYPE double
#define SCALAPACK_PGESV_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGESV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGESV_CALL(n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info) \
    pdgesv_((n), (nrhs), (a), (ia), (ja), (desca), (ipiv), (b), (ib), (jb), (descb), (info))

#include "scalapack_pgesv_test_template.h"