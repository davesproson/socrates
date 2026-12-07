! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************

! Module to set the precision of real variables.

MODULE realtype_rd

  USE, INTRINSIC :: iso_fortran_env, ONLY: real32, real64

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: RealK, RealExt

  ! Internal Real precision within Socrates
  INTEGER, PARAMETER :: RealK=real64

  ! External Real precision for variables passed through the Runes interface
  INTEGER, PARAMETER :: RealExt=real64

END MODULE realtype_rd
