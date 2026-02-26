/* SGEHD2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sgehd2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgehd2: no-underscore C alias for Fortran-convention sgehd2_ */
void sgehd2(int *info) {
    sgehd2_(info);
}
