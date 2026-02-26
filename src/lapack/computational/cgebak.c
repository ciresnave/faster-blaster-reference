/* CGEBAK: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgebak_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgebak: no-underscore C alias for Fortran-convention cgebak_ */
void cgebak(int *info) {
    cgebak_(info);
}
