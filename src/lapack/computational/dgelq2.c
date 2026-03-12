/* DGELQ2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dgelq2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgelq2: no-underscore C alias for Fortran-convention dgelq2_ */
FBR_EXPORT void dgelq2(int *info) {
    dgelq2_(info);
}
