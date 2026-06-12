/* dlasr - Apply a sequence of plane rotations to a real matrix */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlasr_(const char *side, const char *pivot, const char *direct, const int *m,
                                  const int *n, const double *c, const double *s, double *a, const int *lda) {
    int mv = *m;
    int nv = *n;
    int ldav = *lda;

    if (mv == 0 || nv == 0) {
        return;
    }

    if (side[0] == 'L' || side[0] == 'l') {
        int istart;
        int iend;
        int iinc;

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
            int i1;
            int i2;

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

            double ci = c[i];
            double si = s[i];

            for (int j = 0; j < nv; ++j) {
                double t1 = (ci * a[i1 + (j * ldav)]) + (si * a[i2 + (j * ldav)]);
                double t2 = (-(si) * a[i1 + (j * ldav)]) + (ci * a[i2 + (j * ldav)]);
                a[i1 + (j * ldav)] = t1;
                a[i2 + (j * ldav)] = t2;
            }
        }
    } else {
        int jstart;
        int jend;
        int jinc;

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
            int j1;
            int j2;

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

            double cj = c[j];
            double sj = s[j];

            for (int i = 0; i < mv; ++i) {
                double t1 = (cj * a[i + (j1 * ldav)]) + (sj * a[i + (j2 * ldav)]);
                double t2 = (-(sj) * a[i + (j1 * ldav)]) + (cj * a[i + (j2 * ldav)]);
                a[i + (j1 * ldav)] = t1;
                a[i + (j2 * ldav)] = t2;
            }
        }
    }
}