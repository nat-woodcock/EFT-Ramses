module extradof_commons 
  use amr_parameters
  
  ! Scalar field quantities
  !
  ! sf : longitudinal/chi-mode of proca field
  ! sf_src_mean : mean of momentarily solved 5th-force field, meaning sf or cbf
  !               (subroutine in multigrid_fine_commons_extradof.f90)
  ! sf_src_mean2 : the same as sf_src_mean but it is not overwrittin within a
  !                time-step
  ! sf_grad : gradiant of sf
  ! sf_lp : laplacian of longitudinal mode, \nabla^2\chi
  ! cbf : transverse/B-mode of proca field
  !       it interchangeably contains the different components of B_i
  !       bf_src1 : nabla_i\nabla_j\chi\nabdla_j\nabla^2\chi
  !       bf_src2 : nabla_i\chi\nabdla^2\nabla^2\chi
  !       bf_src3 : nabla^2\chi\nabdla_i\nabla^2\chi
  !       bf_src4 : nabla_j\chi\nabla_i\nabdla_j\nabla^2\chi
  real(dp),allocatable,dimension(:)   :: sf
#ifndef OLDINTERP
  real(dp),allocatable,dimension(:)   :: sf_old    ! scalar field of the previous step 
#endif
  real(dp)                            :: sf_src_mean
  real(dp),dimension(1:4)             :: sf_src_mean2
  real(dp),allocatable,dimension(:)   :: sf_src
  real(dp),allocatable,dimension(:,:) :: sf_grad
  real(dp),allocatable,dimension(:)   :: sf_lp
  real(dp),allocatable,dimension(:,:) :: cbf

  ! ------------------------ NSB 13/03/2026 ------------------------ !
  ! Time-dependent background functions for the scalar and Poisson equations
  ! to be defined in ./amr/adaptive_loop.f90
  real(dp) :: func_alpha                           ! alpha function in the modified Poisson equation
  real(dp) :: func_beta                            ! beta  function in the master Vainshtein equation
  real(dp) :: func_gamma                           ! gamma function in the master Vainshtein equation
  real(dp) :: func_Rc2                             ! Rc^2  function in the master Vainshtein equation
  real(dp) :: func_beta_sDGP                       ! beta  function in the sDGP's Vainshtein equation
  real(dp) :: func_Geff                            ! Geff/G for the linearised model's fifth force
  ! ------------------------ NSB 13/03/2026 ------------------------ !

end module extradof_commons
