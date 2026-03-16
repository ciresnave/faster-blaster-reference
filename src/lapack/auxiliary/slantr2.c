/* slantr2 - Norm of a triangular matrix */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT float slantr2_(char *norm, char *uplo, char *diag,
    int *m, int *n, float *a, int *lda) {
    int mm = *m, nn = *n, la = *lda;
    int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    int unit  = (diag[0] == 'U' || diag[0] == 'u');
    int kmax  = mm < nn ? mm : nn;
    float result = 0.0f;
    if (mm <= 0 || nn <= 0) return 0.0f;
    char nc = norm[0];
    if (nc == 'F' || nc == 'f' || nc == 'E' || nc == 'e') {
        if (unit) result = (float)kmax;  /* diagonal = 1 */
        for (int j = 0; j < nn; j++) {
            int ilo = upper ? 0 : (j+1 < mm ? j+1 : mm);
            int ihi = upper ? (j   < mm ? j   : mm) : mm;
            for (int i = ilo; i < ihi; i++) {
                float v = a[i + j*la];
                result += v*v;
            }
        }
        return sqrtf(result);
    }
    if (nc == 'M' || nc == 'm') {
        if (unit) result = 1.0f;
        for (int j = 0; j < nn; j++) {
            int ilo = upper ? 0 : (j+1 < mm ? j+1 : mm);
            int ihi = upper ? (j   < mm ? j   : mm) : mm;
            for (int i = ilo; i < ihi; i++) {
                float v = fabsf(a[i + j*la]);
                if (v > result) result = v;
            }
        }
        return result;
    }
    if (nc == 'I' || nc == 'i') {
        for (int i = 0; i < mm; i++) {
            float rowsum = unit ? 1.0f : 0.0f;
            int jlo = upper ? i : 0;
            int jhi = upper ? nn : (i < nn ? i : nn);
            for (int j = jlo; j < jhi; j++) rowsum += fabsf(a[i + j*la]);
            if (rowsum > result) result = rowsum;
        }
        return result;
    }
    /* '1' norm: max column sum */
    for (int j = 0; j < nn; j++) {
        float colsum = upper ? (j < mm ? (unit ? 1.0f : 0.0f) : 0.0f) :
                               (j < mm ? (unit ? 1.0f : 0.0f) : 0.0f);
        int ilo = upper ? 0 : (j+1 < mm ? j+1 : mm);
        int ihi = upper ? (j   < mm ? j   : mm) : mm;
        for (int i = ilo; i < ihi; i++) colsum += fabsf(a[i + j*la]);
        if (colsum > result) result = colsum;
    }
    return result;
}

