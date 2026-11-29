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

  ! 2026-11-16: telescoping finite-volume discretisation of the master Vainshtein equation (chi / isf = 1 only):
  ! 27-point div_h grad_h, Pi_c (fv_ma_extradof.f90) in place of the 7-point Laplacian and 3/4-point tr(Hbar^2),
  ! GS divisor -1.5, on the fine and the coarse MG levels; fifth force from the vertex-averaged gradient.
  ! With AMR: as the standard scheme, the two outer layers of a refined patch keep interpolated values (not updated);
  ! the force there uses the interpolated 5-point gradient. Default: the standard scheme.
  logical  :: fv_vainshtein=.false.
  ! 2026-11-19: under-relaxation of the FV Gauss-Seidel update (fine and coarse MG levels), sf <- sf - fv_omega*op/dop.
  ! The FV central weight (-1.5) is 4x smaller than the standard -6, so plain GS (fv_omega = 1) can become unstable where
  ! the field is strongly nonlinear (amr_ndgp_fv, job 12364997: divergence on level 11 at a = 0.306). 1 = unchanged.
  real(dp) :: fv_omega=0.5d0   ! default 0.5 since 2026-11-19 (user); 1 = plain GS (faster, can diverge)
  ! 2026-11-19 (fv-hybrid): fv_hybrid = .true. uses the FV operator only for the solve on the domain grid (levelmin, with
  ! its coarse MG levels) and the standard scheme on every refinement level (and the coarse MG levels of their solves);
  ! the fifth force uses the FV vertex-averaged gradient on levelmin only. Default .false. = FV on all levels.
  logical  :: fv_hybrid=.false.
  ! 2026-11-25 (user): fv_stop_filter = .true. applies the domain-level (levelmin) stopping test of the FV solve to the
  ! [1,2,1]/4-per-axis filtered residual and the equally filtered truncation error (mean removed), which removes the
  ! FV operator's hourglass near-null modes from the test (GPU_MG_PM NOTE_FV_hourglass_convergence.md, option 2).
  ! Same thresholds (0.02 trunc, 2% change). Refinement levels unchanged. Default .false. = e453fbd behaviour.
  logical  :: fv_stop_filter=.false.
  ! 2026-11-28 (user): fv_lin7 = .true. uses the standard 7-point Laplacian for the linear term of the Vainshtein
  ! equation wherever the FV operator is active; the Vainshtein term keeps the FV form (2/3) S_c^2 - Pi_c with the
  ! 27-point S_c. Both telescope. The Gauss-Seidel divisor becomes the standard -6 (see fv7_target). Default .false.
  logical  :: fv_lin7=.false.
  ! 2026-11-28 (test): minimum number of domain-level (levelmin) V-cycles of the FV solve before the stopping test may
  ! exit (MAXITER cap kept). 20 reproduces the old forced-20 behaviour, for cycle-by-cycle comparisons. Default 0 = off.
  integer  :: fv_min_vcycles=0
  ! 2026-11-29 (user): mg_stop_all_levels = .true. applies the domain-level stopping rule (residual <= 0.02 trunc, or
  ! < 2% change per V-cycle; MAXITER cap) to the extradof solves on the refinement levels as well, as in the fv-vainshtein
  ! _conv binary (amr_ndgp_fv_w0p5_conv). Default .false. = old refinement rule (residual < 1e-8 absolute, ...).
  logical  :: mg_stop_all_levels=.false.
  ! runtime: is the FV operator active in the current multigrid solve (set in multigrid_fine_extradof)
  logical  :: fv_now=.false.

end module extradof_parameters
