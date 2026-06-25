!==============================================================================!
! module: newton_solver                                                        !
!==============================================================================!
module newton_solver

  implicit none
  private

  ! ---> WE ADDED THIS LINE TO FIX THE COMPILER BUG <---
  integer, parameter :: dp = kind(1.0d0)

  ! Default solver parameters (can be overridden via optional arguments)
  real(dp), parameter :: default_tol     = 1.0D-5
  integer,  parameter :: default_maxiter = 200
  real(dp), parameter :: fd_step         = 1.0D-7               ! finite-difference step

  public :: newton_solve
  public :: newton_fd

contains

  !============================================================================!
  ! subroutine newton_solve                                                    !
  !============================================================================!
  subroutine newton_solve(f, df, x0, root, converged, iters, tol, maxiter)

    interface
      pure function f(x) result(fx)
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

    ! Local variables
    real(dp) :: x, fx, dfx, tol_
    integer  :: maxiter_, iter

    ! Resolve optional parameters
    tol_     = default_tol;     if (present(tol))     tol_     = tol
    maxiter_ = default_maxiter; if (present(maxiter)) maxiter_ = maxiter

    x         = x0
    converged = .false.

    do iter = 1, maxiter_

      fx  = f(x)
      dfx = df(x)

      ! Guard against zero derivative (singular Jacobian)
      if (abs(dfx) < tiny(1.0_dp)) then
        WRITE(*,'(A,I4,A)') '  [newton_solve] WARNING: zero derivative at iter ', iter, '; aborting.'
        exit
      end if

      x = x - fx / dfx

      ! Convergence check on |f(x)|
      if (abs(f(x)) <= tol_) then
        converged = .true.
        exit
      end if

    end do

    root = x
    if (present(iters)) iters = iter

  end subroutine newton_solve


  !============================================================================!
  ! subroutine newton_fd                                                       !
  !============================================================================!
  subroutine newton_fd(f, x0, root, converged, iters, tol, maxiter)

    interface
      pure function f(x) result(fx)
        import dp
        real(dp), intent(in) :: x
        real(dp)             :: fx
      end function f
    end interface

    real(dp),          intent(in)            :: x0
    real(dp),          intent(out)           :: root
    logical,           intent(out)           :: converged
    integer,           intent(out), optional :: iters
    real(dp),          intent(in),  optional :: tol
    integer,           intent(in),  optional :: maxiter

    ! Local variables
    real(dp) :: x, fx, dfx, tol_, h
    integer  :: maxiter_, iter

    tol_     = default_tol;     if (present(tol))     tol_     = tol
    maxiter_ = default_maxiter; if (present(maxiter)) maxiter_ = maxiter

    h         = fd_step
    x         = x0
    converged = .false.

    do iter = 1, maxiter_

      fx  = f(x)
      dfx = ( f(x + h) - f(x - h) ) / (2.0_dp * h)

      if (abs(dfx) < tiny(1.0_dp)) then
        WRITE(*,'(A,I4,A)') '  [newton_fd] WARNING: near-zero FD derivative at iter ', iter, '; aborting.'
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

  end subroutine newton_fd

end module newton_solver