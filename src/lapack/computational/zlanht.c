#include <blas_reference.h>
#include <math.h>

/*
 * ZLANHT - Compute the value of the one-norm, Frobenius norm, infinity-norm,
 * or the largest absolute value of any element of a complex Hermitian tridiagonal
 * matrix. The diagonal is real (double*) and the subdiagonal is complex
 * (double _Complex*).
 *
 * Returns:
 *   'M' or 'm': max(abs(A(i,j)))
 *   '1' or 'O': one norm = infinity norm (symmetric → same)
 *   'I' or 'i': infinity norm
 *   'F' or 'f': Frobenius norm
 *
 * d[0..n-1] is real diagonal, e[0..n-2] is complex subdiagonal.
 */
LAPACK_KERNEL FBR_EXPORT double zlanht_(char *norm, int *n, double *d,
                                         double _Complex *e) {
    const int nv = *n;

    if (nv <= 0) return 0.0;

    char c = norm[0];

    if (c == 'M' || c == 'm') {
        /* Max absolute value */
        double val = 0.0;
        for (int i = 0; i < nv; i++) {
            double dv = fabs(d[i]);
            if (dv > val) val = dv;
        }
        for (int i = 0; i < nv - 1; i++) {
            double ev = cabs(e[i]);
            if (ev > val) val = ev;
        }
        return val;
    }

    if (c == '1' || c == 'O' || c == 'o' || c == 'I' || c == 'i') {
        /* One norm = infinity norm for Hermitian tridiagonal */
        if (nv == 1) return fabs(d[0]);

        double val = 0.0;
        /* Row 0: |d[0]| + |e[0]| */
        double row0 = fabs(d[0]) + cabs(e[0]);
        if (row0 > val) val = row0;
        /* Interior rows: |e[i-1]| + |d[i]| + |e[i]| */
        for (int i = 1; i < nv - 1; i++) {
            double rowi = cabs(e[i - 1]) + fabs(d[i]) + cabs(e[i]);
            if (rowi > val) val = rowi;
        }
        /* Last row: |e[nv-2]| + |d[nv-1]| */
        double rowlast = cabs(e[nv - 2]) + fabs(d[nv - 1]);
        if (rowlast > val) val = rowlast;
        return val;
    }

    if (c == 'F' || c == 'f' || c == 'E' || c == 'e') {
        /* Frobenius norm */
        double sum = 0.0;
        for (int i = 0; i < nv; i++) sum += d[i] * d[i];
        for (int i = 0; i < nv - 1; i++) {
            double ev = cabs(e[i]);
            sum += 2.0 * ev * ev;   /* e[i] and conj(e[i]) in upper + lower */
        }
        return sqrt(sum);
    }

    return 0.0;
}
