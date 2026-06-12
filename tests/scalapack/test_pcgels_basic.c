#include "../test_common.h"

extern void pcgels_(const char *trans, int *m, int *n, int *nrhs,
                    float _Complex *a, int *ia, int *ja, int *desca,
                    float _Complex *b, int *ib, int *jb, int *descb,
                    float _Complex *work, int *lwork, int *info);

static void assert_pcgels_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PGELS_LABEL "pcgels"
#define SCALAPACK_PGELS_TYPE float _Complex
#define SCALAPACK_PGELS_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGELS_ASSERT_EQ(actual, expected, label) assert_pcgels_eq((actual), (expected), (label))
#define SCALAPACK_PGELS_CALL(trans, m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, work, lwork, info) \
    pcgels_((trans), (m), (n), (nrhs), (a), (ia), (ja), (desca), (b), (ib), (jb), (descb), (work), (lwork), (info))

#include "scalapack_pgels_test_template.h"