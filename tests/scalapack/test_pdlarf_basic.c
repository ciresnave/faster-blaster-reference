#include "../test_common.h"

extern void pdlarf_(const char *side, int *m, int *n, const double *v, int *iv, int *jv, int *descv, int *incv,
                    const double *tau, double *c, int *ic, int *jc, int *descc, double *work);
extern void pdlarf(const char *side, int *m, int *n, const double *v, int *iv, int *jv, int *descv, int *incv,
                   const double *tau, double *c, int *ic, int *jc, int *descc, double *work);

#define SCALAPACK_PLARF_FN pdlarf_
#define SCALAPACK_PLARF_ALIAS_FN pdlarf
#define SCALAPACK_PLARF_LABEL "pdlarf"
#define SCALAPACK_PLARF_VALUE_TYPE double
#define SCALAPACK_PLARF_VALUE(value) ((double)(value))
#define SCALAPACK_PLARF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_plarf_real_alias_test_template.h"