! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
!
! Subroutine to calculate transmission and reflection coefficients.
!
!- ---------------------------------------------------------------------
MODULE trans_source_coeff_mod
IMPLICIT NONE
CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'TRANS_SOURCE_COEFF_MOD'
CONTAINS
SUBROUTINE trans_source_coeff(control, n_profile                        &
     , i_layer_first, i_layer_last                                      &
     , tau_dir, tau, sum, diff, lambda, sec_0, path_div                 &
     , gamma_up, gamma_down, omega, ksi_0                               &
     , trans, reflect, trans_0_dir, trans_0, source_coeff               &
     , nd_profile                                                       &
     , id_op_lt, id_op_lb, id_trs_lt, id_trs_lb                         &
     , nd_source_coeff                                                  &
     )


  USE, INTRINSIC :: iso_fortran_env, ONLY: real32
  USE realtype_rd, ONLY: RealK
  USE rad_pcf, ONLY: ip_infra_red, ip_solar, ip_scf_solar_up,           &
                     ip_scf_solar_down, ip_direct_noscaling,            &
                     ip_direct_csr_scaling, ip_scf_ir_1d, ip_scf_ir_2d
  USE socrates_vectlib_mod, ONLY : exp_v
  USE yomhook, ONLY: lhook, dr_hook
  USE parkind1, ONLY: jprb, jpim
  USE def_control, ONLY: StrCtrl

  IMPLICIT NONE

! Control options:
  TYPE(StrCtrl), INTENT(IN) :: control

! Sizes of dummy arrays.
  INTEGER, INTENT(IN) ::                                                &
      nd_profile                                                        &
!       Size allocated for atmospheric profiles
    , id_op_lt                                                          &
!       Topmost declared layer for optical properties
    , id_op_lb                                                          &
!       Bottom declared layer for optical properties
    , id_trs_lt                                                         &
!       Topmost declared layer for transmission coefficients
    , id_trs_lb                                                         &
!       Bottom declared layer for transmission coefficients
    , nd_source_coeff
!       Size allocated for source coefficients


! Dummy variables.
  INTEGER, INTENT(IN) ::                                                &
      n_profile                                                         &
!       Number of profiles
    , i_layer_first                                                     &
!       First layer to consider
    , i_layer_last
!       Last layer to consider

! Optical properties of the layer
  REAL (RealK), INTENT(IN) ::                                           &
      tau(nd_profile, id_op_lt: id_op_lb)                               &
!       Optical depths of layers
    , tau_dir(nd_profile, id_op_lt: id_op_lb)                           &
!       Unscaled optical depths of layers
    , sum(nd_profile, id_op_lt: id_op_lb)                               &
!       Sum of alpha_1 and alpha_2
    , diff(nd_profile, id_op_lt: id_op_lb)                              &
!       Difference of alpha_1 and alpha_2
    , lambda(nd_profile, id_op_lt: id_op_lb)                            &
!       Lambda
    , sec_0(nd_profile)                                                 &
!       Secant of solar zenith angle
    , path_div(nd_profile, id_trs_lt: id_trs_lb)                        &
!       Path scaling for spherical geometry
    , gamma_up(nd_profile, id_op_lt: id_op_lb)                          &
!       Basic solar coefficient for upward radiation
    , gamma_down(nd_profile, id_op_lt: id_op_lb)                        &
!       Basic solar coefficient for downward radiation
    , omega(nd_profile, id_op_lt: id_op_lb)                             &
!       Albedo of single scattering
    , ksi_0(nd_profile, id_op_lt: id_op_lb)
!       Difference in solar scattering fractions

! Transmission and reflection coefficients and coefficients for
! source terms.
  REAL (RealK), INTENT(OUT) ::                                          &
      trans(nd_profile, id_trs_lt: id_trs_lb)                           &
!       Diffuse transmission coefficient
    , reflect(nd_profile, id_trs_lt: id_trs_lb)                         &
!       Diffuse reflection coefficient
    , trans_0(nd_profile, id_trs_lt: id_trs_lb)                         &
!       Direct transmission coefficient
    , trans_0_dir(nd_profile, id_trs_lt: id_trs_lb)                     &
!       Direct transmission coefficient without scaling
    , source_coeff(nd_profile, id_trs_lt: id_trs_lb                     &
        , nd_source_coeff)
!       Source coefficients


! Local variables
  INTEGER                                                               &
      i                                                                 &
!       Loop variable
    , l
!       Loop variable
  REAL (RealK) ::                                                       &
      gamma                                                             &
!       Gamma
    , exponential                                                       &
!       Exponential of scaled optical depth
    , gamma2                                                            &
!       Gamma squared
    , exponential2
!       Exponential squared

! Variables related to the treatment of ill-conditioning
  REAL (RealK) ::                                                       &
      sq_eps_r                                                          &
!       The square root of a real number that is negligible
!       compared to 1.0.
    , tmp_inv                                                           &
!       Temporary work variable
    , tol
!       The tolerance used for switching to the asymptotic form
!       of the quadratic source function term.

  REAL (RealK) ::                                                       &
      temp(nd_profile),                                                 &
      temp_in(nd_profile)

! Variables for the non-singular form of the solar source coefficients
  REAL (RealK) ::                                                       &
      exp_lambda_tau(nd_profile, id_trs_lt: id_trs_lb)                  &
!       Exponential of scaled optical depth, retained
    , s_path(nd_profile)                                                &
!       Secant of the solar zenith angle or scaled spherical path
    , x                                                                 &
!       ABS(lambda-s)*tau
    , phi                                                               &
!       (1-EXP(-x))/x
    , big_E                                                           &
!       (EXP(-s*tau)-EXP(-lambda*tau))/(lambda-s)
    , k_fac                                                             &
!       omega*s/((sum+lambda)*(1-exponential2*gamma2))
    , m_fac                                                             &
!       (sum-ksi_0*lambda)/(lambda+s)
    , n_fac                                                             &
!       sum+ksi_0*lambda
    , one_m_ee0
!       1-EXP(-lambda*tau)*EXP(-s*tau)

! Variables for the cancellation-free form of the IR source coefficients
  INTEGER :: n
!       Loop variable for series
  REAL (RealK) ::                                                       &
      x2                                                                &
!       x squared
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

  CHARACTER(LEN=*), PARAMETER :: RoutineName='TRANS_SOURCE_COEFF'


  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_in,zhook_handle)

! Set the tolerances used in avoiding ill-conditioning, testing
! on any variable.
  sq_eps_r=SQRT(EPSILON(sq_eps_r))
  tol=SQRT(sq_eps_r)

! Determine the diffuse transmission and reflection coefficients.

  DO i=i_layer_first, i_layer_last
    DO l=1, n_profile
      temp_in(l)=-lambda(l,i)*tau(l,i)
    END DO
    CALL exp_v(n_profile, temp_in, temp)
    DO l=1, n_profile
      exponential=temp(l)
      exp_lambda_tau(l, i)=exponential
      exponential2=exponential*exponential
      gamma=(sum(l, i)-lambda(l, i)) / (sum(l, i)+lambda(l, i))
      gamma2=gamma*gamma
      tmp_inv=1.0_RealK / ( 1.0_RealK - exponential2*gamma2 )
      trans(l, i)=exponential*(1.0_RealK-gamma2)*tmp_inv
      reflect(l, i)=gamma*(1.0_RealK-exponential2)*tmp_inv
    END DO
  END DO



  IF (control%isolir == ip_solar) THEN

!   Calculate the direct transmission and the source coefficients
!   for the solar beam: in the solar case these are
!   the coefficients which will multiply the direct flux at the
!   top of the layer to give the source terms for the upward
!   diffuse flux and the total downward flux.

    IF (control%l_nonsingular_solar_source) THEN

!     Non-singular form: the 1/(lambda-s) terms cancel 
      DO i=i_layer_first, i_layer_last

        IF (control%l_spherical_solar) THEN
          DO l=1, n_profile
            s_path(l) = path_div(l, i)
          END DO
        ELSE
          DO l=1, n_profile
            s_path(l) = sec_0(l)
          END DO
        END IF

        DO l=1, n_profile
          temp(l) = -tau(l,i)*s_path(l)
        END DO

        CALL exp_v(n_profile,temp,trans_0(1,i))

        IF (.NOT. control%l_spherical_solar .AND.                       &
            (control%i_direct_tau == ip_direct_noscaling .OR.           &
             control%i_direct_tau == ip_direct_csr_scaling)) THEN
          DO l=1, n_profile
             temp(l) = -tau_dir(l,i)*sec_0(l)
          END DO
          CALL exp_v(n_profile,temp,trans_0_dir(1,i))
        END IF

        DO l=1, n_profile
          temp_in(l) = -ABS(lambda(l, i)-s_path(l))*tau(l, i)
        END DO
        CALL exp_v(n_profile,temp_in,temp)

        DO l=1, n_profile
          x = -temp_in(l)

          IF (x >= 0.5_RealK) THEN
            phi = (1.0_RealK-temp(l))/x
          ELSE IF (temp(l) == 1.0_RealK) THEN
            phi = 1.0_RealK
          ELSE
            phi = (1.0_RealK-temp(l))/(-LOG(temp(l)))
          END IF

          exponential=exp_lambda_tau(l, i)
          big_E = MAX(exponential, trans_0(l, i))*tau(l, i)*phi
          gamma=(sum(l, i)-lambda(l, i)) / (sum(l, i)+lambda(l, i))
          tmp_inv=1.0_RealK                                             &
            / ( 1.0_RealK - (exponential*exponential)*(gamma*gamma) )
          k_fac = omega(l, i)*s_path(l)*tmp_inv                         &
            / (sum(l, i)+lambda(l, i))
          m_fac = (sum(l, i)-ksi_0(l, i)*lambda(l, i))                  &
            / (lambda(l, i)+s_path(l))
          n_fac = sum(l, i)+ksi_0(l, i)*lambda(l, i)
          one_m_ee0 = 1.0_RealK-exponential*trans_0(l, i)
          source_coeff(l, i, ip_scf_solar_up) = k_fac                   &
            *(one_m_ee0*m_fac - exponential*gamma*n_fac*big_E)
          source_coeff(l, i, ip_scf_solar_down) = k_fac                 &
            *(n_fac*big_E - exponential*gamma*one_m_ee0*m_fac)
        END DO

        IF (.NOT. control%l_spherical_solar) THEN
          DO l=1, n_profile
            source_coeff(l, i, ip_scf_solar_up)                         &
              = source_coeff(l, i, ip_scf_solar_up) - reflect(l, i)
            source_coeff(l, i, ip_scf_solar_down)                       &
              = source_coeff(l, i, ip_scf_solar_down)                   &
              + trans_0(l, i) - trans(l, i)
          END DO
        END IF

      END DO

    ELSE IF (control%l_spherical_solar) THEN
      DO i=i_layer_first, i_layer_last
        DO l=1, n_profile
          temp(l) = -tau(l,i)*path_div(l,i)
        END DO
        CALL exp_v(n_profile,temp,trans_0(1,i))
        DO l=1, n_profile
          source_coeff(l, i, ip_scf_solar_up)                           &
            = gamma_up(l, i)-reflect(l, i)*gamma_down(l, i)             &
            - gamma_up(l, i)*trans(l, i)*trans_0(l, i)
          source_coeff(l, i, ip_scf_solar_down)=trans_0(l, i)           &
            *(gamma_down(l, i)-gamma_up(l, i)*reflect(l, i))            &
            - gamma_down(l, i)*trans(l, i)
        END DO
      END DO
    ELSE
      DO i=i_layer_first, i_layer_last
        DO l=1, n_profile
          temp(l) = -tau(l,i)*sec_0(l)
        END DO
        CALL exp_v(n_profile,temp,trans_0(1,i))
        IF (control%i_direct_tau == ip_direct_noscaling .OR.            &
            control%i_direct_tau == ip_direct_csr_scaling) THEN
          DO l=1, n_profile
             temp(l) = -tau_dir(l,i)*sec_0(l)
          END DO
          CALL exp_v(n_profile,temp,trans_0_dir(1,i))
        END IF
        DO l=1, n_profile
          source_coeff(l, i, ip_scf_solar_up)                           &
            =(gamma_up(l, i)-reflect(l, i)                              &
            *(1.0_RealK+gamma_down(l, i)))                              &
            -gamma_up(l, i)*trans(l, i)*trans_0(l, i)
          source_coeff(l, i, ip_scf_solar_down)=trans_0(l, i)           &
            *(1.0_RealK+gamma_down(l, i)                                &
            -gamma_up(l, i)*reflect(l, i))                              &
            -(1.0_RealK+gamma_down(l, i))*trans(l, i)
        END DO
      END DO
    END IF

  ELSE IF (control%isolir == ip_infra_red) THEN

!   In the case of infra-red radiation, the first source
!   coefficient holds the multiplier for the first difference
!   of the Planckian function across the layer, and the second
!   that for the second difference.

    IF (control%l_cancellation_free_ir_source) THEN

!     Cancellation-free form: the factors that vanish in thin layers
!     are carried by phi(x) and kappa(x), with x = lambda*tau.
      DO i=i_layer_first, i_layer_last
        DO l=1, n_profile
          x = lambda(l, i)*tau(l, i)
          exponential = exp_lambda_tau(l, i)
          IF (x < x_phi_switch) THEN
            phi = phi_c(13)
            DO n=12, 0, -1
              phi = phi_c(n) + x*phi
            END DO
          ELSE
            phi = (1.0_RealK-exponential)/x
          END IF
          source_coeff(l, i, ip_scf_ir_1d) = 2.0_RealK*phi              &
            / (2.0_RealK + (sum(l, i)-lambda(l, i))*tau(l, i)*phi)
        END DO
      END DO

      IF (control%l_ir_source_quad) THEN
        DO i=i_layer_first, i_layer_last
          DO l=1, n_profile
            x = lambda(l, i)*tau(l, i)
            x2 = x*x
            exponential = exp_lambda_tau(l, i)
            IF (x < x_phi_switch) THEN
              phi = phi_c(13)
              DO n=12, 0, -1
                phi = phi_c(n) + x*phi
              END DO
            ELSE
              phi = (1.0_RealK-exponential)/x
            END IF
            IF (x < x_kappa_switch) THEN
              kappa = kappa_c(6)
              DO n=5, 0, -1
                kappa = kappa_c(n) + x2*kappa
              END DO
            ELSE
              kappa = (x*(1.0_RealK+exponential)/(1.0_RealK-exponential) &
                - 2.0_RealK)/x2
            END IF
            source_coeff(l, i, ip_scf_ir_2d) = -2.0_RealK*lambda(l, i)  &
              *x*phi*kappa                                              &
              / ((sum(l, i)+lambda(l, i))                               &
              + (sum(l, i)-lambda(l, i))*exponential)
          END DO
        END DO
      END IF

    ELSE

    DO i=i_layer_first, i_layer_last
      DO l=1, n_profile

!       A tolerance is added to the numerator and the denomiator
!       to avoid ill-conditioning at small optical depths.

        source_coeff(l, i, ip_scf_ir_1d)=(1.0_RealK-trans(l, i)         &
          +reflect(l, i)+sq_eps_r)                                      &
          /(sq_eps_r+tau(l, i)*sum(l, i))

      END DO
    END DO


    IF (control%l_ir_source_quad) THEN

!     Quadratic correction to source function.
!     This correction is very ill-conditioned for
!     small optical depths so the asymptotic form is then used.

      DO i=i_layer_first, i_layer_last
        DO l=1, n_profile
          IF (tau(l, i) > tol) THEN
            source_coeff(l, i, ip_scf_ir_2d)                            &
              =-2.0_RealK                                               &
              *(1.0_RealK-trans(l, i)-reflect(l, i)+sq_eps_r)           &
              /(diff(l, i)*tau(l, i)+sq_eps_r)
          ELSE
            source_coeff(l, i, ip_scf_ir_2d)                            &
              =-2.0_RealK+diff(l, i)*tau(l, i)
          END IF
          source_coeff(l, i, ip_scf_ir_2d)                              &
            =-(1.0_RealK+reflect(l, i)+trans(l, i)                      &
            +source_coeff(l, i, ip_scf_ir_2d))                          &
            /(sum(l, i)*tau(l, i)+sq_eps_r)
        END DO
      END DO

    END IF

    END IF

  END IF


  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName,zhook_out,zhook_handle)

END SUBROUTINE trans_source_coeff
END MODULE trans_source_coeff_mod
