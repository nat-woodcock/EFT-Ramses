!==============================================================================!
! 1. THE MOCK AMR ENVIRONMENT (Global Parameters)                              !
!==============================================================================!
module amr_test_env
  implicit none
  
  ! Define double precision
  integer, parameter :: dp = kind(1.0d0)
  
  ! Your global cosmological variables
  real(dp) :: s, q, omega_m0, omega_DE0, a

end module amr_test_env


!==============================================================================!
! 2. BAOJIU'S NEWTON SOLVER MODULE                                             !
!==============================================================================!
module newton_solver
  ! ---> THIS IS THE NEW LINE THAT FIXES THE ERROR <---
  use amr_test_env, only: dp
  
  implicit none
  private

  real(dp), parameter :: default_tol     = 1.0D-12
  integer,  parameter :: default_maxiter = 200
  real(dp), parameter :: fd_step         = 1.0D-7

  public :: newton_solve

contains

  subroutine newton_solve(f, df, x0, root, converged, iters, tol, maxiter)
    interface
      pure function f(x) result(fx)
        ! We must import dp here so the interface knows what it is
        import dp
        real(dp), intent(in) :: x
        real(dp)             :: fx
      end function f

      pure function df(x) result(dfx)
        import dp
        real(dp), intent(in) :: x
        real(dp)             :: dfx
      end function df
    end interface

    real(dp),          intent(in)            :: x0
    real(dp),          intent(out)           :: root
    logical,           intent(out)           :: converged
    integer,           intent(out), optional :: iters
    real(dp),          intent(in),  optional :: tol
    integer,           intent(in),  optional :: maxiter

    real(dp) :: x, fx, dfx, tol_
    integer  :: maxiter_, iter

    tol_     = default_tol;     if (present(tol))     tol_     = tol
    maxiter_ = default_maxiter; if (present(maxiter)) maxiter_ = maxiter

    x         = x0
    converged = .false.

    do iter = 1, maxiter_
      fx  = f(x)
      dfx = df(x)

      if (abs(dfx) < tiny(1.0_dp)) then
        WRITE(*,'(A,I4,A)') '  [newton_solve] WARNING: zero derivative at iter ', iter, '; aborting.'
        exit
      end if

      x = x - fx / dfx

      if (abs(f(x)) <= tol_) then
        converged = .true.
        exit
      end if
    end do

    root = x
    if (present(iters)) iters = iter
  end subroutine newton_solve

end module newton_solver


!==============================================================================!
! 3. TEST PROGRAM – Solving GCCG / cG over a range of 'a'                      !
!==============================================================================!
program test_gccg

  use amr_test_env    
  use newton_solver   
  implicit none
  
  real(dp) :: E_root, alpha_B
  logical  :: converged
  integer  :: iters, i
  integer, parameter :: num_steps = 20

  ! 1. Set the initial model parameters
  s = 3.0D0
  q = 5.0D0
  omega_m0 = 0.3_dp
  omega_DE0 = 0.7_dp

  WRITE(*,*) '=== GCCG Evolution History ==='
  WRITE(*,'(A6, A15, A20)') 'a', 'E(a)', 'alpha_B(a)'
  WRITE(*,*) '-------------------------------------------'

  ! 2. Loop over cosmic time (from a=0.1 to a=1.0)
  do i = 1, num_steps
      ! Calculate the current scale factor for this step
      a = 0.1_dp + real(i - 1, dp) * (0.9_dp / real(num_steps - 1, dp))
      
      ! We guess E = 1.0 / a**1.5 (a better guess for the early universe)
      call newton_solve(f_gccg, df_gccg, x0=(1.0_dp/(a**1.5_dp)), root=E_root, converged=converged, iters=iters)
      
      if (converged) then
          ! Calculate alpha_B using Eq. 56
          alpha_B = -s * q * omega_DE0 * (E_root**(-(s + 2.0_dp)))
          
          ! Print the row of data
          WRITE(*,'(F6.3, F15.5, F20.5)') a, E_root, alpha_B
      else
          WRITE(*,*) 'Solver failed at a = ', a
      end if
  end do

contains

  pure function f_gccg(E) result(fE)
    use amr_test_env   
    implicit none
    real(dp), intent(in) :: E
    real(dp)             :: fE
    fE = E**(s + 2.0_dp) - omega_m0 * (a**(-3.0_dp)) * (E**s) - omega_DE0
  end function f_gccg

  pure function df_gccg(E) result(dfE)
    use amr_test_env   
    implicit none
    real(dp), intent(in) :: E
    real(dp)             :: dfE
    dfE = (s + 2.0_dp) * (E**(s + 1.0_dp)) - s * omega_m0 * (a**(-3.0_dp)) * (E**(s - 1.0_dp))
  end function df_gccg

end program test_gccg