#include "../test_common.h"

extern void pzgels_(const char *trans, int *m, int *n, int *nrhs,
                    double _Complex *a, int *ia, int *ja, int *desca,
                    double _Complex *b, int *ib, int *jb, int *descb,
                    double _Complex *work, int *lwork, int *info);

static void assert_pzgels_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGELS_LABEL "pzgels"
#define SCALAPACK_PGELS_TYPE double _Complex
#define SCALAPACK_PGELS_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGELS_ASSERT_EQ(actual, expected, label) assert_pzgels_eq((actual), (expected), (label))
#define SCALAPACK_PGELS_CALL(trans, m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, work, lwork, info) \
    pzgels_((trans), (m), (n), (nrhs), (a), (ia), (ja), (desca), (b), (ib), (jb), (descb), (work), (lwork), (info))

#include "scalapack_pgels_test_template.h"