extern int cgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk);

#define GEMM_PACK_GET_SIZE_FN cgemm_pack_get_size
#define GEMM_PACK_GET_SIZE_LABEL "cgemm_pack_get_size"
#define GEMM_PACK_GET_SIZE_ELEM_SIZE ((int) sizeof(float _Complex))

#include "gemm_pack_get_size_test_template.h"
