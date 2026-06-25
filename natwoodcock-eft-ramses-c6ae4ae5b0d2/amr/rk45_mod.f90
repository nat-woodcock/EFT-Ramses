module rk45_mod

  use extradof_parameters ! To bring in global variables for bg and pt
  implicit none

  ! Dormand-Prince RK5(4) Butcher tableau coefficients
  real(8), parameter ::                 &
    c2  =      1.0d0/     5.0d0,        &
    c3  =      3.0d0/    10.0d0,        &
    c4  =      4.0d0/     5.0d0,        &
    c5  =      8.0d0/     9.0d0,        &
    a21 =      1.0d0/     5.0d0,        &
    a31 =      3.0d0/    40.0d0,        &
    a32 =      9.0d0/    40.0d0,        &
    a41 =     44.0d0/    45.0d0,        &
    a42 = -   56.0d0/    15.0d0,        &
    a43 =     32.0d0/     9.0d0,        &
    a51 =  19372.0d0/  6561.0d0,        &
    a52 = -25360.0d0/  2187.0d0,        &
    a53 =  64448.0d0/  6561.0d0,        &
    a54 = -  212.0d0/   729.0d0,        &
    a61 =   9017.0d0/  3168.0d0,        &
    a62 = -  355.0d0/    33.0d0,        &
    a63 =  46732.0d0/  5247.0d0,        & 
    a64 =     49.0d0/   176.0d0,        &
    a65 = - 5103.0d0/ 18656.0d0,        & 
    b1  =     35.0d0/   384.0d0,        &
    b3  =    500.0d0/  1113.0d0,        &
    b4  =    125.0d0/   192.0d0,        &
    b5  = - 2187.0d0/  6784.0d0,        &
    b6  =     11.0d0/    84.0d0,        &
    e1  =     71.0d0/ 57600.0d0,        &
    e3  = -   71.0d0/ 16695.0d0,        &
    e4  =     71.0d0/  1920.0d0,        &
    e5  = -17253.0d0/339200.0d0,        &
    e6  =     22.0d0/   525.0d0,        &
    e7  = -    1.0d0/    40.0d0

contains

  ! The Function for x=N and y=rho_DE/rho_DE0
  function f(N, rho_ratio) result(drho_dN)
    real(8), intent(in) :: N, rho_ratio
    real(8)             :: drho_dN
    real(8)             :: w_DE

    w_DE = param_bg_1 + param_bg_2*(1.0d0-dexp(N))
    drho_dN = -3.0d0*(1.0d0+w_DE)*rho_ratio
  end function f

  ! The Exact Answer Key for exact solution for checks.
  function exact_solution(N) result(rho_exact)
    real(8), intent(in) :: N
    real(8)             :: rho_exact
    
    rho_exact = dexp( -3.0d0*(1.0d0 + param_bg_1 + param_bg_2)*N + 3.0d0*param_bg_2*(dexp(N) - 1.0d0) )
  end function exact_solution

  ! The RK45 Math Engine
  subroutine rk45_step(N, rho_ratio, h, tol, N_new, rho_ratio_new, h_new, accepted)
    real(8), intent(in)  :: N, rho_ratio, h, tol
    real(8), intent(out) :: N_new, rho_ratio_new, h_new
    logical, intent(out) :: accepted

    real(8) :: k1, k2, k3, k4, k5, k6, k7
    real(8) :: err, scale

    k1 = h * f(N,                  rho_ratio)
    k2 = h * f(N + c2*h,           rho_ratio + a21*k1)
    k3 = h * f(N + c3*h,           rho_ratio + a31*k1 + a32*k2)
    k4 = h * f(N + c4*h,           rho_ratio + a41*k1 + a42*k2 + a43*k3)
    k5 = h * f(N + c5*h,           rho_ratio + a51*k1 + a52*k2 + a53*k3 + a54*k4)
    k6 = h * f(N + h,              rho_ratio + a61*k1 + a62*k2 + a63*k3 + a64*k4 + a65*k5)

    rho_ratio_new = rho_ratio + b1*k1 + b3*k3 + b4*k4 + b5*k5 + b6*k6
    k7 = h * f(N + h, rho_ratio_new)

    err = abs(e1*k1 + e3*k3 + e4*k4 + e5*k5 + e6*k6 + e7*k7)
    scale = tol * (1.0d0 + abs(rho_ratio))

    if (err <= scale) then
      accepted = .true.
      N_new    = N + h
    else
      accepted = .false.
      N_new    = N
      rho_ratio_new = rho_ratio
    end if

    if (err > 0.0d0) then
      h_new = h * min(5.0d0, max(0.2d0, 0.9d0 * (scale/err)**0.2d0))
    else
      h_new = h * 5.0d0
    end if
  end subroutine rk45_step

  ! The Simulation Driver
  subroutine integrate(N0, rho_ratio_0, N_end, tol, h_init)
    real(8), intent(in) :: N0, rho_ratio_0, N_end, tol, h_init
    real(8) :: N, rho_ratio, h, N_new, rho_ratio_new, h_new
    integer :: step, max_steps
    logical :: accepted

    max_steps = 1000000
    N = N0
    rho_ratio = rho_ratio_0
    h = h_init

    write(*,'(A6, 3A25)') "Step", "N = ln(a)", "rho_ratio (numerical)", "rho_ratio (exact)"
    write(*,'(A6, 3A25)') "----", "---------", "---------------------", "-----------------"
    write(*,'(I6, 3ES25.10)') 0, N, rho_ratio, exact_solution(N) 

    do step = 1, max_steps
      if (N + h > N_end) h = N_end - N
      if (h <= 0.0d0) exit

      call rk45_step(N, rho_ratio, h, tol, N_new, rho_ratio_new, h_new, accepted)

      if (accepted) then
        N = N_new
        rho_ratio = rho_ratio_new
        
        write(*,'(I6, 3ES25.10)') step, N, rho_ratio, exact_solution(N)
        if (abs(N - N_end) < 1.0d-14) exit
      end if
      h = h_new
    end do

    write(*,*)
    write(*,'(A, ES12.4)') "Final absolute error: ", abs(rho_ratio - exact_solution(N_end))

  end subroutine integrate

end module rk45_mod

!program main
!  use rk45_mod
!  implicit none
!
!  real(8) :: N0, rho_ratio_0, N_end, tol, h_init
!
!  N0          = log(0.1d0)            ! start of integration
!  rho_ratio_0 = exact_solution(N0)    ! initial condition
!  N_end       = log(1.0d0)            ! end of integration
!  tol         = 1.0d-8                ! local error tolerance
!  h_init      = 0.1d0                 ! initial step size
!
!  write(*,*) "==============================================="
!  write(*,*) " RK45 Solver: DE Continuity Equation (CPL)     "
!  write(*,'(A, F5.2, A, F5.2)') " w0 = ", param_bg_1, ", wa = ", param_bg_2
!  write(*,*) "==============================================="
!  write(*,*)
!
!  call integrate(N0, rho_ratio_0, N_end, tol, h_init)
!
!end program main
