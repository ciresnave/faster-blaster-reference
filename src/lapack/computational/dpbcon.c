/* DPBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dpbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpbcon: no-underscore C alias for Fortran-convention dpbcon_ */
void dpbcon(int *info) {
    dpbcon_(info);
}
