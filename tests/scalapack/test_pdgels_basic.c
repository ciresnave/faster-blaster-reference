#include "../test_common.h"

extern void pdgels_(const char *trans, int *m, int *n, int *nrhs,
                    double *a, int *ia, int *ja, int *desca,
                    double *b, int *ib, int *jb, int *descb,
                    double *work, int *lwork, int *info);

#define SCALAPACK_PGELS_LABEL "pdgels"
#define SCALAPACK_PGELS_TYPE double
#define SCALAPACK_PGELS_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PGELS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PGELS_CALL(trans, m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, work, lwork, info) \
    pdgels_((trans), (m), (n), (nrhs), (a), (ia), (ja), (desca), (b), (ib), (jb), (descb), (work), (lwork), (info))

#include "scalapack_pgels_test_template.h"