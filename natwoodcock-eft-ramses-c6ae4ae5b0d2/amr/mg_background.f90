!==============================================================================!
! module: mg_background                                                        !
! Purpose: Central library for all Modified Gravity background physics models.   !
!==============================================================================!
module mg_background
  ! Bring in the global EFT parameters directly from RAMSES!
  use extradof_parameters
  
  implicit none
  
  ! --- Global Mailboxes for the Solver ---
  ! We still need these for variables that change over time
  real(dp) :: mg_a         ! The scale factor
  real(dp) :: mg_omega_m   ! The matter density 
  
contains

  ! ========================================================================
  ! 1. GCCG MODEL
  ! s = param_bg_1
  ! q = param_bg_2 (or param_pt_1, depending on what you mapped it to)
  ! ========================================================================
  pure function f_gccg(E) result(fE)
    real(dp), intent(in) :: E
    real(dp)             :: fE
    
    ! Notice how we just use param_bg_1 directly in the math!
    fE = E**(param_bg_1 + 2.0d0) - mg_omega_m * (mg_a**(-3.0d0)) * (E**param_bg_1) - (1.0d0 - mg_omega_m)
  end function f_gccg


  pure function df_gccg(E) result(dfE)
    real(dp), intent(in) :: E
    real(dp)             :: dfE
    
    dfE = (param_bg_1 + 2.0d0) * (E**(param_bg_1 + 1.0d0)) - &
          param_bg_1 * mg_omega_m * (mg_a**(-3.0d0)) * (E**(param_bg_1 - 1.0d0))
  end function df_gccg

end module mg_background