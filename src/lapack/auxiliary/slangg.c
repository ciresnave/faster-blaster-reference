/* slangg - Combined norm of two n×n general matrices A and B */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT float slangg_(char *norm, int *n, float *a, int *lda, float *b, int *ldb) {
    int nn = *n, la = *lda, lb = *ldb;
    float result = 0.0f;
    if (nn <= 0) return 0.0f;
    char nc = norm[0];
    if (nc == 'F' || nc == 'f' || nc == 'E' || nc == 'e') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                float va = a[i + j*la], vb = b[i + j*lb];
                result += va*va + vb*vb;
            }
        }
        return sqrtf(result);
    }
    if (nc == 'M' || nc == 'm') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                float va = fabsf(a[i + j*la]);
                float vb = fabsf(b[i + j*lb]);
                float v = va > vb ? va : vb;
                if (v > result) result = v;
            }
        }
        return result;
    }
    if (nc == 'I' || nc == 'i') {
        /* Infinity norm: max row sum */
        for (int i = 0; i < nn; i++) {
            float rowsum = 0.0f;
            for (int j = 0; j < nn; j++) rowsum += fabsf(a[i + j*la]) + fabsf(b[i + j*lb]);
            if (rowsum > result) result = rowsum;
        }
        return result;
    }
    /* '1' norm: max column sum */
    for (int j = 0; j < nn; j++) {
        float colsum = 0.0f;
        for (int i = 0; i < nn; i++) colsum += fabsf(a[i + j*la]) + fabsf(b[i + j*lb]);
        if (colsum > result) result = colsum;
    }
    return result;
}

