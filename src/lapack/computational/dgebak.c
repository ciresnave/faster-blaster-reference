/* DGEBAK: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dgebak_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgebak: no-underscore C alias for Fortran-convention dgebak_ */
void dgebak(int *info) {
    dgebak_(info);
}
