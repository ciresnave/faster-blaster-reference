/* CPBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpbcon: no-underscore C alias for Fortran-convention cpbcon_ */
void cpbcon(int *info) {
    cpbcon_(info);
}
