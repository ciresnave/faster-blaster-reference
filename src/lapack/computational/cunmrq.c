/* CUNMRQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cunmrq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunmrq: no-underscore C alias for Fortran-convention cunmrq_ */
void cunmrq(int *info) {
    cunmrq_(info);
}
