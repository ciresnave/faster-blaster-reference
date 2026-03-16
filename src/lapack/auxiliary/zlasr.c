/* zlasr - Apply a sequence of plane rotations to a double complex matrix */
/* Identical algorithm to slasr but operates on double _Complex matrix with real c,s */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlasr_(char *side, char *pivot, char *direct, int *m, int *n,
                       double *c, double *s, double _Complex *a, int *lda) {
    int mv = *m, nv = *n, ldav = *lda;
    if (mv == 0 || nv == 0)
        return;

    if (side[0] == 'L' || side[0] == 'l') {
        int istart, iend, iinc;
        if (direct[0] == 'F' || direct[0] == 'f') {
            istart = 0;
            iend = mv - 1;
            iinc = 1;
        } else {
            istart = mv - 2;
            iend = -1;
            iinc = -1;
        }
        for (int i = istart; iinc > 0 ? i < iend : i > iend; i += iinc) {
            int i1, i2;
            if (pivot[0] == 'V' || pivot[0] == 'v') {
                i1 = i;
                i2 = i + 1;
            } else if (pivot[0] == 'T' || pivot[0] == 't') {
                i1 = 0;
                i2 = i + 1;
            } else {
                i1 = i;
                i2 = mv - 1;
            }
            double ci = c[i], si = s[i];
            for (int j = 0; j < nv; j++) {
                double _Complex t1 = ci * a[i1 + j * ldav] + si * a[i2 + j * ldav];
                double _Complex t2 = -si * a[i1 + j * ldav] + ci * a[i2 + j * ldav];
                a[i1 + j * ldav] = t1;
                a[i2 + j * ldav] = t2;
            }
        }
    } else {
        int jstart, jend, jinc;
        if (direct[0] == 'F' || direct[0] == 'f') {
            jstart = 0;
            jend = nv - 1;
            jinc = 1;
        } else {
            jstart = nv - 2;
            jend = -1;
            jinc = -1;
        }
        for (int j = jstart; jinc > 0 ? j < jend : j > jend; j += jinc) {
            int j1, j2;
            if (pivot[0] == 'V' || pivot[0] == 'v') {
                j1 = j;
                j2 = j + 1;
            } else if (pivot[0] == 'T' || pivot[0] == 't') {
                j1 = 0;
                j2 = j + 1;
            } else {
                j1 = j;
                j2 = nv - 1;
            }
            double cj = c[j], sj = s[j];
            for (int i = 0; i < mv; i++) {
                double _Complex t1 = cj * a[i + j1 * ldav] + sj * a[i + j2 * ldav];
                double _Complex t2 = -sj * a[i + j1 * ldav] + cj * a[i + j2 * ldav];
                a[i + j1 * ldav] = t1;
                a[i + j2 * ldav] = t2;
            }
        }
    }
}

/* zlasr: no-underscore C alias for Fortran-convention zlasr_ */
FBR_EXPORT void zlasr(char *side, char *pivot, char *direct, int *m, int *n,
           double *c, double *s, double _Complex *a, int *lda) {
    zlasr_(side, pivot, direct, m, n, c, s, a, lda);
}
