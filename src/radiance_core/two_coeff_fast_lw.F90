! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
!
! Subroutine to calculate coefficients in the two-stream equations.
!
! Method:
!   The basic two-stream coefficients in the differential
!   equations are calculated on the assumption that scattering
!   can be ignored this routine is therefore only suitable
!   for use in the IR region. These coefficients are then used
!   to determine the transmission and reflection coefficients.
!   Coefficients for determining the solar or infra-red source
!   terms are also calculated.
!
!- ---------------------------------------------------------------------
MODULE two_coeff_fast_lw_mod
IMPLICIT NONE
CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'TWO_COEFF_FAST_LW_MOD'
CONTAINS
SUBROUTINE two_coeff_fast_lw(n_profile                                  &
    , i_layer_first, i_layer_last                                       &
    , l_ir_source_quad, l_cancellation_free_ir_source                   &
    , tau, trans, source_coeff                                          &
    , nd_profile, nd_layer, id_lt, id_lb, nd_source_coeff               &
    )


  USE, INTRINSIC :: iso_fortran_env, ONLY: real32
  USE realtype_rd, ONLY: RealK
  USE socrates_vectlib_mod, ONLY: exp_v
  USE rad_pcf, ONLY: ip_scf_ir_1d,ip_scf_ir_2d
  USE yomhook, ONLY: lhook, dr_hook
  USE parkind1, ONLY: jprb, jpim

  IMPLICIT NONE


! Sizes of dummy arrays.
  INTEGER, INTENT(IN) ::                                                &
      nd_profile                                                        &
!       Size allocated for atmospheric profiles
    , nd_layer                                                          &
!       Size allocated for atmospheric layers
    , id_lt                                                             &
!       Topmost declared layer of optical depths
    , id_lb                                                             &
!       Bottom declared layer of optical depths
    , nd_source_coeff
!       Size allocated for source coefficients


! Dummy arguments.
  INTEGER, INTENT(IN) ::                                                &
      n_profile                                                         &
!       Number of profiles
    , i_layer_first                                                     &
!       First layer to process
    , i_layer_last
!       Last layer to process
  LOGICAL, INTENT(IN) ::                                                &
      l_ir_source_quad                                                  &
!       Use a quadratic source function
    , l_cancellation_free_ir_source
!       Use the cancellation-free form of the source coefficients

! Optical properties of layer:
  REAL (RealK), INTENT(IN) ::                                           &
      tau(nd_profile, id_lt: id_lb)
!       Optical depths


! Coefficients in the two-stream equations:
  REAL (RealK), INTENT(OUT) ::                                          &
      trans(nd_profile, nd_layer)                                       &
!       Diffuse transmission coefficient
    , source_coeff(nd_profile, nd_layer, nd_source_coeff)
!       Source coefficients in two-stream equations


! Local variables.
  INTEGER                                                               &
      i                                                                 &
!       Loop variable
    , l
!       Loop variable

  INTEGER :: n_in
!       Number of elements for vector exponential

! Variables related to the treatment of ill-conditioning
  REAL (RealK) ::                                                       &
      sq_eps_r                                                          &
!       The square root of a real number that is negligible
!       compared to 1.0.
    , tol                                                               &
!       The tolerance used for switching to the asymptotic form
!       of the quadratic source function term.
    , trans_in(nd_profile, nd_layer)
!       Temporary variable

! Variables for the cancellation-free form of the source coefficients
  INTEGER :: n
!       Loop variable for series
  REAL (RealK) ::                                                       &
      x                                                                 &
!       1.66*tau
    , x2                                                                &
!       x squared
    , phi                                                               &
!       (1-EXP(-x))/x
    , kappa
!       (x*COTH(x/2)-2)/x**2
  REAL (RealK), PARAMETER ::                                            &
      phi_c(0:13) = [                                                   &
        1.0_RealK, -1.0_RealK/2.0_RealK, 1.0_RealK/6.0_RealK,           &
        -1.0_RealK/24.0_RealK, 1.0_RealK/120.0_RealK,                   &
        -1.0_RealK/720.0_RealK, 1.0_RealK/5040.0_RealK,                 &
        -1.0_RealK/40320.0_RealK, 1.0_RealK/362880.0_RealK,             &
        -1.0_RealK/3628800.0_RealK, 1.0_RealK/39916800.0_RealK,         &
        -1.0_RealK/479001600.0_RealK, 1.0_RealK/6227020800.0_RealK,     &
        -1.0_RealK/87178291200.0_RealK ]                                &
!       Taylor coefficients of (1-EXP(-x))/x
    , kappa_c(0:6) = [                                                  &
        1.0_RealK/6.0_RealK, -1.0_RealK/360.0_RealK,                    &
        1.0_RealK/15120.0_RealK, -1.0_RealK/604800.0_RealK,             &
        1.0_RealK/23950080.0_RealK,                                     &
        -691.0_RealK/653837184000.0_RealK,                              &
        1.0_RealK/37362124800.0_RealK ]                                 &
!       Taylor coefficients of kappa in powers of x**2
    , x_phi_switch = 0.5_RealK                                          &
!       Below this x, phi is evaluated from its series
    , x_kappa_switch = MERGE(2.0_RealK, 0.5_RealK, RealK == real32)
!       Below this x, kappa is evaluated from its series

  INTEGER(KIND=jpim), PARAMETER :: zhook_in  = 0
  INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1
  REAL(KIND=jprb)               :: zhook_handle

  CHARACTER(LEN=*), PARAMETER :: RoutineName='TWO_COEFF_FAST_LW'


  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! Set the tolerances used in avoiding ill-conditioning, testing
! on any variable.
  sq_eps_r=SQRT(EPSILON(sq_eps_r))
  tol=SQRT(sq_eps_r)

  DO i=i_layer_first, i_layer_last
    DO l=1, n_profile
      trans_in(l, i)=-1.66e+00_RealK*tau(l, i)
    END DO
    DO l=n_profile+1, nd_profile
      trans_in(l, i)=0.0e+00_RealK
    END DO
  END DO
  n_in=nd_profile*(i_layer_last-i_layer_first+1)
  CALL exp_v(n_in                                                       &
    , trans_in(1, i_layer_first), trans(1, i_layer_first))

  IF (l_cancellation_free_ir_source) THEN

!   Cancellation-free form: the factors that vanish in thin layers
!   are carried by phi(x) and kappa(x), with x = 1.66*tau.
    DO i=i_layer_first, i_layer_last
      DO l=1, n_profile
        x = 1.66e+00_RealK*tau(l, i)
        IF (x < x_phi_switch) THEN
          phi = phi_c(13)
          DO n=12, 0, -1
            phi = phi_c(n) + x*phi
          END DO
        ELSE
          phi = (1.0_RealK-trans(l, i))/x
        END IF
        source_coeff(l, i, ip_scf_ir_1d) = phi
      END DO
    END DO

    IF (l_ir_source_quad) THEN
      DO i=i_layer_first, i_layer_last
        DO l=1, n_profile
          x = 1.66e+00_RealK*tau(l, i)
          x2 = x*x
          IF (x < x_kappa_switch) THEN
            kappa = kappa_c(6)
            DO n=5, 0, -1
              kappa = kappa_c(n) + x2*kappa
            END DO
          ELSE
            kappa = (x*(1.0_RealK+trans(l, i))/(1.0_RealK-trans(l, i))  &
              - 2.0_RealK)/x2
          END IF
          source_coeff(l, i, ip_scf_ir_2d)                              &
            = -x*source_coeff(l, i, ip_scf_ir_1d)*kappa
        END DO
      END DO
    END IF

  ELSE

  DO i=i_layer_first, i_layer_last
    DO l=1, n_profile
      source_coeff(l, i, ip_scf_ir_1d)                                  &
        =(1.0e+00_RealK-trans(l, i)+sq_eps_r)                           &
        /(1.66e+00_RealK*tau(l, i)+sq_eps_r)
    END DO
  END DO

  IF (l_ir_source_quad) THEN
!   Quadratic correction to source function.
!   This correction is very ill-conditioned for
!   small optical depths so the asymptotic form is then used.
    DO i=i_layer_first, i_layer_last
      DO l=1, n_profile
        IF (tau(l, i) > tol) THEN
          source_coeff(l, i, ip_scf_ir_2d)                              &
            =-(1.0e+00_RealK+trans(l, i)                                &
            -2.0e+00_RealK*source_coeff(l, i, ip_scf_ir_1d))            &
            /(1.66e+00_RealK*tau(l, i)+sq_eps_r)
        ELSE
          source_coeff(l, i, ip_scf_ir_2d)                              &
            =-(1.0e+00_RealK+trans(l, i)                                &
            -2.0e+00_RealK+1.66e+00_RealK*tau(l, i))                    &
            /(1.66e+00_RealK*tau(l, i)+sq_eps_r)
        END IF
      END DO
    END DO
  END IF

  END IF


  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

END SUBROUTINE two_coeff_fast_lw
END MODULE two_coeff_fast_lw_mod
