subroutine adaptive_loop
  use amr_commons
  use amr_parameters
  use hydro_commons
  use pm_commons
  use poisson_commons
  use cooling_module
  use extradof_commons
  use extradof_parameters
  use newton_solver
  use mg_background
#ifdef RT
  use rt_hydro_commons
#endif
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer      :: ilevel,idim,ivar,info
  real(kind=8) :: tt1,tt2
  real(kind=4) :: real_mem,real_mem_tot
  real(dp)     :: EE,twoEEp,EpoE           ! H/H0, 2E*E', E'/E 
  real(dp)     :: pre_factor               ! for the cvG model
  real(dp)     :: omega_la,omega_p,omega_ml
  real(dp)     :: alpha_B,alpha_Bp
  real(dp)     :: w_DE,w_DEp               ! w_DE(a), w'_DE(a)
  real(dp)     :: omega_DE,omega_DEp       ! Omega_DE(a), Omega'_DE(a)
  ! ------------------------ Nat 21/03/2026 ------------------------ !
  real(dp)     :: rho_DE_rat               ! rho_DE(a)/rho_DE0
  logical      :: converged

  converged=.false.

#ifndef WITHOUTMPI
  tt1=MPI_WTIME(info)
#endif


  call init_amr                            ! Initialise AMR variables
  call init_time                           ! Initialise time variables
  if(hydro) call init_hydro                ! Initialise hydro variables
#ifdef RT
  if(rt.or.neq_chem) &
       call rt_init_hydro                  ! Initialise radiation variables
#endif
  if(poisson) call init_poisson_extradof   ! Initialise poisson and extradof variables
#ifdef ATON
  if(aton)call init_radiation              ! Initialise radiation variables
#endif
  if(nrestart==0) call init_refine         ! Build initial AMR grid
  if(cooling.and..not.neq_chem) &
       call set_table(dble(aexp))          ! Initialise cooling look up table
  if(pic) call init_part                   ! Initialise particle variables
  if(pic) call init_tree                   ! Initialise particle tree
  if(nrestart==0) call init_refine_2       ! Build initial AMR grid again

#ifndef WITHOUTMPI
  tt2 = MPI_WTIME(info)
  if(myid==1) write(*,*) 'Time elapsed since startup:',tt2-tt1
#endif

  if(myid==1)then
     write(*,*) 'Initial mesh structure'
     do ilevel=1,nlevelmax
        if(numbtot(1,ilevel)>0) write(*,999) ilevel,numbtot(1:4,ilevel)
     end do
  end if

  nstep_coarse_old=nstep_coarse

  if(myid==1) write(*,*) 'Starting time integration' 

  ! ------------------------ NSB 13/03/2026 ------------------------ !
  if(count([sDGP,nDGP,cvG,EFT]).eq.1) then
     open(unit=1234, file='background.txt')
  end if
  ! ------------------------ NSB 13/03/2026 ------------------------ !

  do

#ifndef WITHOUTMPI
     tt1=MPI_WTIME(info)
#endif
  ! ------------------------ NSB 13/03/2026 ------------------------ !
     if(count([sDGP,nDGP,cvG,EFT])>1) then
        write(*,*)'Setting incompatibility error: pleaase specify only one model for the simulation.'
        call clean_stop
     endif

     if(count([sDGP,nDGP,cvG,EFT]).eq.0) then
        func_Geff = 1.0d0                                                                         ! LCDM 
        if(extradof ) then
           write(*,*)'Setting incompatibility error: LCDM does not allow a scalar field.'
           call clean_stop
        endif
        if(extradof2) then
           write(*,*)'Setting incompatibility error: LCDM must have a LCDM background.'
           call clean_stop
        endif
        if(extradof3) then
           write(*,*)'Setting incompatibility error: LCDM does not allow a fifth force.'
           call clean_stop
        endif
        if(extradof4) then
           write(*,*)'Setting incompatibility error: LCDM does not allow for extradof4.'
           call clean_stop
        endif
     endif

     if(extradof .and. extradof3) then
        write(*,*)'Setting incompatibility error: cant have both screened and unscreend fifth force.'
        call clean_stop
     endif

     ! All Vainshtein-type models
     ! Need to calcualte the following time-dependent functions:
     !   func_Geff:  used in ./pm/move_fine.f90 and ./pm/synchro_fine.f90 to get the screened fifth force
     !   func_alpha: used in ./pm/move_fine.f90 and ./pm/synchro_fine.f90 to get the screened fifth force
     !   func_beta:  used in ./poisson/multigrid_fine_fine/\coarse_extradof.f90 as part of the scalar EoM
     !   func_gamma: used in ./poisson/multigrid_fine_fine/\coarse_extradof.f90 as part of the scalar EoM
     if(sDGP) then                                                                                ! sDGP model
        if(extradof4) then
           write(*,*)'Setting incompatibility error: sDGP does not allow for extradof4.'
           call clean_stop
        endif
        if(.not. extradof2) then
           write(*,*)'Setting incompatibility error: sDGP cant have a LCDM background.'
           call clean_stop
        endif
  
        ! For sDGP param_pt_1 is Omega_rc=1/(4*H0^2*rc^2)
        omega_ml   = omega_m/aexp**3+param_pt_1
        EE         = dsqrt(omega_ml)+dsqrt(param_pt_1)                                            ! E = H/H0

        func_alpha = 0.5d0                                                                        ! Eq.(04) in Notes
        func_beta  = -(0.5d0*omega_m/aexp**3+param_pt_1)/dsqrt(param_pt_1*omega_ml)               ! Eq.(03) in Notes
        func_Rc2   = 0.25d0/param_pt_1                                                            ! Eq.(05) in Notes

        func_beta_sDGP = -(0.5d0*omega_m/aexp**3+param_pt_1)/dsqrt(param_pt_1*omega_ml)           ! sDGP beta function

        func_gamma = func_beta/func_Rc2                                                           ! Eq.(23) in Notes
        func_Geff  = 1.0d0+2.0d0*func_alpha/(3.0d0*func_beta)                                     ! Eq.(24) in Notes
        if(.not.extradof3) func_Geff = 1.0d0                                                      ! QCDM case

        write(1234,'(A,8(F16.10,2x))') 'sDGP',aexp,EE,func_alpha,func_beta,func_beta_sDGP,func_Rc2,func_gamma,func_Geff
     endif

     if(nDGP) then                                                                                ! nDGP model
        if(extradof4) then
           write(*,*)'Setting incompatibility error: nDGP does not allow for extradof4.'
           call clean_stop
        endif

        ! For nDGP param_pt_1 is Omega_rc=1/(4*H0^2*rc^2)
        func_alpha = 0.5d0                                                                        ! Eq.(08) in Notes
        func_Rc2   = 0.25d0/param_pt_1                                                            ! Eq.(09) in Notes

        func_beta_sDGP = -(0.5d0*omega_m/aexp**3+0.25d0)/dsqrt(0.25d0*(omega_m/aexp**3+0.25d0))   ! sDGP beta function for Omega_rc=0.25

        if(.not. extradof2) then                                                                  ! nDGP with LCDM background
           omega_la   = 1.0d0-omega_m                                                             ! Omega_Lambda
           omega_ml   = omega_m/aexp**3+omega_la

           EE         = dsqrt(omega_m/aexp**3+omega_ml)                                           ! Eq.(11) in Notes

           func_beta  = 1.0d0+(0.5d0*omega_m/aexp**3+omega_la)/dsqrt(param_pt_1*omega_ml)         ! Eq.(10) in Notes

           func_gamma = func_beta/func_Rc2
           func_Geff  = 1.0d0+2.0d0*func_alpha/(3.0d0*func_beta)                                  ! Eq.(24) in Notes
           if(.not.extradof3) func_Geff = 1.0d0                                                   ! QCDM case

           write(1234,'(A,8(F16.10,2x))') 'nDGP+Q',aexp,EE,func_alpha,func_beta,func_beta_sDGP,func_Rc2,func_gamma,func_Geff
        else                                                                                      ! nDGP with an extra Lambda
           ! For this model we have param_bg_1 = f_phi
           omega_la   = (1.0d0-param_bg_1)*(1.0d0-omega_m)                                        ! Omega_Lambda
           omega_ml   = omega_m/aexp**3+omega_la

           EE         = dsqrt(omega_ml+param_pt_1)-dsqrt(param_pt_1)                              ! Eq.(16) in Notes

           func_beta  = (0.5d0*omega_m/aexp**3+param_pt_1+omega_la)/dsqrt(param_pt_1*(omega_ml+param_pt_1))     
                                                                                                  ! Eq.(15) in Notes

           func_gamma = func_beta/func_Rc2                                                        ! Eq.(23) in Notes
           func_Geff  = 1.0d0+2.0d0*func_alpha/(3.0d0*func_beta)                                  ! Eq.(24) in Notes
           if(.not.extradof3) func_Geff = 1.0d0                                                   ! QCDM case

           write(1234,'(A,8(F16.10,2x))') 'nDGP+Lambda',aexp,EE,func_alpha,func_beta,func_beta_sDGP,func_Rc2,func_gamma,func_Geff
        endif

     endif

     if(cvG) then ! cvG and cG models (on tracker): note that csG is the limit of cvG with beta_3=0
        if(.not. extradof2) then
           write(*,*)'Setting incompatibility error: cvG/csG does not support LCDM background currently. Please consult the authors.'
           call clean_stop
        endif

        ! For cvG we have param_bg_1 = f_phi
        omega_la = (1.0d0-param_bg_1)*(1.0d0-omega_m)                                             ! Omega_Lambda
        omega_p  =        param_bg_1 *(1.0d0-omega_m)                                             ! Omega_phi 
        omega_ml = omega_m/aexp**3+omega_la                                                       ! Omega_m/a^3+Omega_Lambda
        EE       = dsqrt(0.5d0*(omega_ml+dsqrt(omega_ml**2+4.0d0*omega_p)))                       ! Eq.(25) in Notes
        twoEEp   = -1.5d0*omega_m/aexp**3*(1.0d0+omega_ml/dsqrt(omega_ml**2+4.0d0*omega_p))       ! 2E*E'

        ! For cvG we have param_pt_1 = beta_3
        pre_factor = (0.5d0*param_pt_1/omega_p)**(1.0d0/3.0d0)

        ! Implicit expressions for alpha, beta and Rc^2: comment out these or the below lines
        func_alpha = pre_factor*omega_p/EE**2                                                     ! Eq.(18) in Notes
        func_beta  = 2.0d0/3.0d0*(param_pt_1-pre_factor*(twoEEp-EE**2+omega_p/EE**2))             ! Eq.(17) in Notes
        func_Rc2   = 2.0d0*(pre_factor*EE)**2                                                     ! Eq.(19) in Notes

        ! Explicit expressions for alpha, beta and Rc^2: comment out these or the above lines
!       func_alpha = 0.5d0*pre_factor*(dsqrt(omega_ml**2+4.0d0*omega_p)-omega_ml)                 ! explicity expression for alpha
!       func_beta  = 2.5d0*omega_m/aexp**3+omega_la &
!                & + 1.5d0*omega_m/aexp**3*omega_ml/dsqrt(omega_ml**2+4.0d0*omega_p)
!       func_beta  = 2.0d0/3.0d0*pre_factor*func_beta 
!       func_beta  = 2.0d0/3.0d0*param_pt_1+func_beta                                             ! explicit expression for beta
!       func_Rc2   = pre_factor**2*(omega_ml+dsqrt(omega_ml**2+4.0d0*omega_p))                    ! explicit expression for Rc^2

        func_beta_sDGP = -(0.5d0*omega_m/aexp**3+0.25d0)/dsqrt(0.25d0*(omega_m/aexp**3+0.25d0))   ! beta  for sDGP with Omega_rc=0.25

        func_gamma = func_beta**2/(func_beta_sDGP*func_Rc2)                                       ! Eq.(23) in Notes
        func_Geff  = 1.0d0+2.0d0*func_alpha/(3.0d0*func_beta)                                     ! Eq.(24) in Notes
        if(.not.extradof3) func_Geff = 1.0d0                                                      ! QCDM case

        write(1234,'(A,8(F16.10,2x))') 'cvG',aexp,EE,func_alpha,func_beta,func_beta_sDGP,func_Rc2,func_gamma,func_Geff

        func_alpha = func_alpha*func_beta_sDGP/func_beta                                          ! Eq.(21) in Notes
        func_beta  = func_beta_sDGP                                                               ! Eq.(20) in Notes
     endif

     if(EFT) then                                                                                 ! EFT parameterised model
        if(extradof4) then
           write(*,*)'Setting incompatibility error: EFT does not allow for extradof4.'
           call clean_stop
        endif
      
      ! ------------------------ Nat 21/03/2026 ------------------------ !
      ! ==================================================================== !
      ! GCCG EXTENSION BLOCK - NAT
      ! ==================================================================== !
      ! >>>>> START OF YOUR NEW ADDITIONS >>>>>
        if (GCCG) then 
          ! 1. Fill the mailboxes for the central mg_background module
          mg_a       = aexp
          mg_omega_m = omega_m

          ! 2. Solve for the Expansion Rate (EE) using Baojiu's solver
          call newton_solve(f_gccg, df_gccg, x0=(1.0d0/(aexp**1.5d0)), root=EE, converged=converged)
          
          if (.not. converged) then
              write(*,*) 'GCCG Solver failed to converge at aexp =', aexp
              call clean_stop
          end if

          ! 3. Calculate the Dark Energy Density (Omega_DE)
          omega_DE = 1.0d0 - omega_m/aexp**3/EE**2  

          ! 4. Calculate E'/E using the exact analytic derivative
          ! Note: param_bg_1 is 's'
          EpoE = (-3.0d0 * omega_m * (aexp**(-3.0d0)) * (EE**(param_bg_1 - 1.0d0))) / df_gccg(EE)
          
          ! 5. Calculate Omega_DE'
          omega_DEp = (1.0d0 - omega_DE)*(3.0d0 + 2.0d0*EpoE)

          ! 6. Calculate alpha_B and its derivative alpha_Bp
          ! Note: param_bg_1 is 's', param_bg_2 is 'q'
          alpha_B  = -param_bg_1 * param_bg_2 * (1.0d0 - omega_m) * (EE**(-(param_bg_1 + 2.0d0)))
          alpha_Bp = -(param_bg_1 + 2.0d0) * EpoE * alpha_B

          ! 7. DEFINE w_DE 
          w_DE = (-2.0d0/3.0d0 * EpoE - 1.0d0) / omega_DE

      ! ==================================================================== !
      ! STANDARD EFT BLOCK (Original w0-wa parameterization)
      ! ==================================================================== !

      else
        ! --------- must be hard-coded for the specific EFT parameterisation --------- !
        w_DE       = param_bg_1+param_bg_2*(1.0d0-aexp)                                          ! w_DE(a)
        w_DEp      =           -param_bg_2* aexp                                           ! w'_DE(a), '=d/dN, N=ln(a)
        rho_DE_rat = dexp(-3.0d0*param_bg_2*(1.0d0-aexp))/ &
                   & aexp**(3.0d0*(1.0d0+param_bg_1+param_bg_2))                                 ! rho_DE(a)/rho_DE0
        EE         = dsqrt(omega_m/aexp**3+(1.0d0-omega_m)*rho_DE_rat)                           ! H(a)/H_0
        ! --------- must be hard-coded for the specific EFT parameterisation --------- !

        omega_DE   = 1.0d0-omega_m/aexp**3/EE**2                                                 ! Omega_DE(a)
        EpoE       = -1.5d0*(1.0d0+omega_DE*w_DE)                                                ! E'/E
        omega_DEp  = (1.0d0-omega_DE)*(3.0d0+2.0d0*EpoE)                                         ! Omega'_DE(a)

        ! --------- must be hard-coded for the specific EFT parameterisation --------- !
        alpha_B    = param_pt_1 * omega_DE                                   ! alpha_B parameter
        alpha_Bp   = param_pt_1 * omega_DEp                          ! alpha'_B
        ! --------- must be hard-coded for the specific EFT parameterisation --------- !
      endif
        func_alpha = alpha_B
        func_beta = -2.0d0/3.0d0 * ( -(3.0d0 * omega_DE * (1.0d0 + w_DE)) / (2.0d0 * alpha_B) + &                ! alpha for EFT parameterised model
                   &                 EpoE + alpha_Bp/alpha_B + 1.0d0 + alpha_B )   !might be flipped                     ! beta  for EFT parameterised model
        func_Rc2   = 2.0d0*EE**(-2) !might be flipped                                                              ! Rc^2  for EFT parameterised model 
        func_beta_sDGP = -(0.5d0*omega_m/aexp**3+0.25d0)/dsqrt(0.25d0*(omega_m/aexp**3+0.25d0))   ! beta  for sDGP with Omega_rc=0.25

        func_gamma = func_beta**2/(func_beta_sDGP*func_Rc2)                                      ! Eq.(23) in Notes
        func_Geff  = 1.0d0+2.0d0*func_alpha/(3.0d0*func_beta)                                     ! Eq.(24) in Notes
        if(.not.extradof3) func_Geff = 1.0d0                                                      ! QCDM case

        write(1234,'(A,9(F16.10,2x))') 'EFT',aexp,EE,EpoE,func_alpha,func_beta,func_beta_sDGP,func_Rc2,func_gamma,func_Geff

        func_alpha = func_alpha*func_beta_sDGP/func_beta                                         ! Eq.(21) in Notes
        func_beta  = func_beta_sDGP                                                              ! Eq.(20) in Notes
     
   end if
  ! ------------------------ NSB 13/03/2026 ------------------------ !

     if(verbose) write(*,*) 'Entering amr_step_coarse'

     epot_tot=0.0D0  ! Reset total potential energy
     ekin_tot=0.0D0  ! Reset total kinetic energy
     mass_tot=0.0D0  ! Reset total mass
     eint_tot=0.0D0  ! Reset total internal energy

#ifdef SOLVERmhd
     emag_tot=0.0D0  ! Reset total magnetic energy
#endif

     ! Make new refinements
     if(levelmin.lt.nlevelmax .and..not.static)then
        call refine_coarse
        do ilevel=1,levelmin
           call build_comm(ilevel)
           call make_virtual_fine_int(cpu_map(1),ilevel)
           if(hydro) then
#ifdef SOLVERmhd
              do ivar=1,nvar+3
#else
              do ivar=1,nvar
#endif
                 call make_virtual_fine_dp(uold(1,ivar),ilevel)
#ifdef SOLVERmhd
              end do
#else
              end do
#endif
              if(simple_boundary)call make_boundary_hydro(ilevel)
           endif
#ifdef RT
           if(rt)then
              do ivar=1,nrtvar
                 call make_virtual_fine_dp(rtuold(1,ivar),ilevel)
              end do
              if(simple_boundary)call rt_make_boundary_hydro(ilevel)
           endif
#endif
           if(poisson)then
              call make_virtual_fine_dp(phi(1),ilevel)
              do idim=1,ndim
                 call make_virtual_fine_dp(f(1,idim),ilevel)
              end do
           end if

           if(extradof)then
              call make_virtual_fine_dp(sf(1),ilevel)
              call make_virtual_fine_dp(sf_src(1),ilevel)
              do idim=1,ndim
                 call make_virtual_fine_dp(sf_grad(1,idim),ilevel)
              end do
              if(extradof4)then
                 call make_virtual_fine_dp(sf_lp(1),ilevel)
                 do idim=1,ndim
                    call make_virtual_fine_dp(cbf(1,idim),ilevel)
                 end do
              end if
           end if
           if(ilevel<levelmin) call refine_fine(ilevel)
        end do
     end if

     ! Call base level
     call amr_step(levelmin,1)

     if(levelmin.lt.nlevelmax .and..not. static) then
        do ilevel=levelmin-1,1,-1
           ! Hydro book-keeping
           if(hydro) then
              call upload_fine(ilevel)
#ifdef SOLVERmhd
              do ivar=1,nvar+3
#else
              do ivar=1,nvar
#endif
                 call make_virtual_fine_dp(uold(1,ivar),ilevel)
#ifdef SOLVERmhd
              end do
#else
              end do
#endif
              if(simple_boundary) call make_boundary_hydro(ilevel)
           end if
#ifdef RT
           ! Radiation book-keeping
           if(rt) then
              call rt_upload_fine(ilevel)
              do ivar=1,nrtvar
                 call make_virtual_fine_dp(rtuold(1,ivar),ilevel)
              end do
              if(simple_boundary) call rt_make_boundary_hydro(ilevel)
           end if
#endif
           ! Gravity book-keeping
           if(poisson) then
              call make_virtual_fine_dp(phi(1),ilevel)
              do idim=1,ndim
                 call make_virtual_fine_dp(f(1,idim),ilevel)
              end do
           end if
           ! vector-field book-keeping
           if(extradof) then
              call make_virtual_fine_dp(sf(1),ilevel)
              call make_virtual_fine_dp(sf_src(1),ilevel)
              do idim=1,ndim
                 call make_virtual_fine_dp(sf_grad(1,idim),ilevel)
              end do
              if(extradof4)then
                 call make_virtual_fine_dp(sf_lp(1),ilevel)
                 do idim=1,ndim
                    call make_virtual_fine_dp(cbf(1,idim),ilevel)
                 end do
              end if
           end if
        end do
        
        ! Build refinement map
        do ilevel=levelmin-1,1,-1
           call flag_fine(ilevel,2)
        end do
        call flag_coarse
     end if

     ! New coarse time-step
     nstep_coarse=nstep_coarse+1

#ifndef WITHOUTMPI
     tt2=MPI_WTIME(info)
     if(mod(nstep_coarse,ncontrol)==0) then
        call getmem(real_mem)
        call MPI_ALLREDUCE(real_mem,real_mem_tot,1,MPI_REAL,MPI_MAX,MPI_COMM_WORLD,info)
        if(myid==1) then
           write(*,*)'Time elapsed since last coarse step:',tt2-tt1
           call writemem(real_mem_tot)
        endif
     endif
#endif

  end do
  
  ! ------------------------ NSB 13/03/2026 ------------------------ !
  if(count([sDGP,nDGP,cvG,EFT]).eq.1) then
     close(1234)
  endif
  ! ------------------------ NSB 13/03/2026 ------------------------ !

999 format(' Level ',I2,' has ',I10,' grids (',3(I8,','),')')


end subroutine adaptive_loop
