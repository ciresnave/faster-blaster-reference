#include "../test_common.h"

extern void pslarf_(const char *side, int *m, int *n, const float *v, int *iv, int *jv, int *descv, int *incv,
                    const float *tau, float *c, int *ic, int *jc, int *descc, float *work);
extern void pslarf(const char *side, int *m, int *n, const float *v, int *iv, int *jv, int *descv, int *incv,
                   const float *tau, float *c, int *ic, int *jc, int *descc, float *work);

#define SCALAPACK_PLARF_FN pslarf_
#define SCALAPACK_PLARF_ALIAS_FN pslarf
#define SCALAPACK_PLARF_LABEL "pslarf"
#define SCALAPACK_PLARF_VALUE_TYPE float
#define SCALAPACK_PLARF_VALUE(value) ((float)(value))
#define SCALAPACK_PLARF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_plarf_real_alias_test_template.h"