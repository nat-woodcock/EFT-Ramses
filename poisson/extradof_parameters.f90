module extradof_parameters
  use amr_parameters

  ! speed of light [meter/sec]
  real(dp) :: sol=299792458.0d0

  ! ------------------------ NSB 13/03/2026 ------------------------ !
  ! user-defined model parameters for background evolution
  !   sDGP: needs no free background parameters  
  !   nDGP, csG, cvG: needs 1 free parameter, param_bg_1=f_phi
  !   EFT: needs 2 free parameters, param_bg_1=w0, param_bg_2=wa
  !        other EFT parameterisation may need more parameters which must be defined accordingly
  real(dp) :: param_bg_1 = 2d0
  real(dp) :: param_bg_2 = 0.5d0
  real(dp) :: param_bg_3 = 0.0d0
  real(dp) :: param_bg_4 = 0.0d0
  real(dp) :: param_bg_5 = 0.0d0

  ! user-defined model parameters for perturbation vevlution
  !   sDGP, nDGP: needs 1 free parameter, param_pt_1=Omega_rc=1/(4*H0^2*rc^2)
  !   cvG, csG: needs 1 free parameter, param_pt_1=beta_3 of 2007.03042 (beta_3->0 is the csG limit)
  !   EFT: needs 1 free parameter, param_pt_1=c_B in the alpha_B function
  !        other EFT parameterisation may need more parameters which must be defined accordingly
  real(dp) :: param_pt_1 = 0.25D0
  real(dp) :: param_pt_2 = 0.0D0
  real(dp) :: param_pt_3 = 0.0D0
  real(dp) :: param_pt_4 = 0.0D0
  real(dp) :: param_pt_5 = 0.0D0
  ! ------------------------ NSB 13/03/2026 ------------------------ !

  integer  :: ngs_fine_extradof_pre   = 20  ! pre-smoothing factor
  integer  :: ngs_fine_extradof_pst   = 3   ! post-smoothing factor
  integer  :: ngs_coarse_extradof_pre = 20  ! pre-smoothing factor
  integer  :: ngs_coarse_extradof_pst = 3   ! post-smoothing factor

end module extradof_parameters
