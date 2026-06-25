module gadget_ramses_tools
  real(kind=4), dimension(:,:), allocatable :: pos ! positions of particles in Mpc
  real(kind=4), dimension(:,:), allocatable :: vel ! velocities of particles in km/s
  integer,      dimension(:),   allocatable :: pid ! particle identity
contains
  !===============================================================================
  ! CONTENTS :
  ! ++++++++++
  !
  ! write_gadget : writes a (single) GADGET file
  !
  !=======================================================================
  subroutine ramses_to_gadget(filein,fileout,verbose,megaverbose, &
 &                     Lbox,hubble,omega0,omegaL,aexp)
  !=======================================================================
  ! Lbox (real 4)         : size of the box in Mpc
  ! hubble (real 4)       : H0/100 where H0 is the present time Hubble 
  !                         constant expressed in km/s/Mpc
  ! omega0                : the density parameter
  ! omegaL                : the cosmological constant
  ! aexp                  : the value of the expansion factor normalized
  !                         to unity at present time
  !=======================================================================  
    character(len=*) :: filein,fileout
    logical :: verbose, megaverbose
    real(kind=4) :: Lbox,hubble,omega0,omegaL,aexp

    integer :: impi,nmpi,nparttot,npart
    character(len=6) :: string
    character(len=255) :: filempi

    call read_ramses(filein,-1,nparttot,npart,nmpi,Lbox,1,.true.,verbose,megaverbose)
    if (nmpi <= 1) then
       write(*,*) 'ERROR in ramses_to_gadget :'
       write(*,*) 'Single file conversion not yet implemented'
       STOP
    endif
    if (nmpi > 10000) then
       write(*,*) 'ERROR in ramses_to_gadget :'
       write(*,*) 'nmpi should be smaller or equal than 10000'
       STOP
    endif
    do icpu=1,nmpi
       call read_ramses(filein,icpu,nparttot,npart,nmpi,Lbox,0,.true.,verbose,megaverbose)
       impi=icpu-1
       call convtoasc(impi,string)
       if (impi < 10) then
          filempi=trim(fileout)//string(6:6)
       elseif (impi < 100) then
          filempi=trim(fileout)//string(5:6)
       elseif (impi < 1000) then
          filempi=trim(fileout)//string(4:6)
       else
          filempi=trim(fileout)//string(3:6)
       endif
       call write_gadget(filempi,npart,nparttot,verbose,megaverbose,nmpi,Lbox,hubble,omega0,omegaL,aexp)
       deallocate(pos,vel,pid)
    enddo
  end subroutine ramses_to_gadget

  !=======================================================================
  subroutine read_ramses(filein,icpu,nparttot,npart,nmpi,Lbox,option, &
 &                       velocities,verbose,megaverbose)
  !=======================================================================
    character(len=*) :: filein
    integer :: icpu
    integer :: nmpi,option,nparttot,npart
    logical :: velocities,verbose,megaverbose
    real(kind=4) :: Lbox

    integer, parameter :: lin=10
    integer, parameter :: option_init=1
    
    character(len=6) :: string
    character(len=255) :: filempi
    integer :: impi,ncpup,npartp,ndimp,nstar
    real(kind=8), allocatable, dimension(:) :: tmpmpi
    integer,      allocatable, dimension(:) :: tmpmpi2


    if (option==option_init) then
       call convtoasc(1,string)
       filempi=trim(filein)//string(2:6)
       open(unit=lin,file=filempi,form='unformatted',status='old')
       read(lin) nmpi
       close(lin)
       nparttot=0
       npart=0
       do impi=1,nmpi
          call convtoasc(impi,string)
          filempi=trim(filein)//string(2:6)
 
          open(unit=lin,file=filempi,form='unformatted',status='old')
          read(lin) ncpup
          read(lin) ndimp
          read(lin) npartp
          npart=max(npart,npartp)
          if (megaverbose) write(*,*) 'icpu,ndimp,npartp=',impi,ndimp,npartp
          nparttot=nparttot+npartp
          close(lin)
       enddo
       if (megaverbose)  write(*,*) 'Found ',nparttot,' particles'
       if (ndimp /= 3) then
          write(*,*) 'ERROR in read_ramses : only 3D data possible.'
          STOP
       endif
       return
    endif

    if (icpu > nmpi) then
       write(*,*) 'wrong value of icpu.'
       STOP
    endif       

    if (icpu < 0) then       
       npart=nparttot
       allocate(pos(3,npart))
       if (velocities) allocate(vel(3,npart))
       allocate(pid(npart))

       npart=0
       do impi=1,nmpi
          call convtoasc(impi,string)
          filempi=trim(filein)//string(2:6)
 
          open(unit=lin,file=filempi,form='unformatted',status='old')
          read(lin) ncpup
          read(lin) ndimp
          read(lin) npartp
          read(lin)
          read(lin) nstar
          read(lin)
          read(lin)
          read(lin)
          if (nstar > 0) then
             write(*,*) 'ERROR in gadget_ramses_tools : this is not a pure RAMSES DM file'
             STOP
          endif
          if (megaverbose) write(*,*) 'Read file '//trim(filempi)
          allocate(tmpmpi(npartp))
          read(lin) tmpmpi
          pos(1,npart+1:npart+npartp)=tmpmpi(1:npartp)*Lbox
          read(lin) tmpmpi
          pos(2,npart+1:npart+npartp)=tmpmpi(1:npartp)*Lbox
          read(lin) tmpmpi
          pos(3,npart+1:npart+npartp)=tmpmpi(1:npartp)*Lbox
          if (velocities) then
             read(lin) tmpmpi
             vel(1,npart+1:npart+npartp)=tmpmpi(1:npartp)
             read(lin) tmpmpi
             vel(2,npart+1:npart+npartp)=tmpmpi(1:npartp)
             read(lin) tmpmpi
             vel(3,npart+1:npart+npartp)=tmpmpi(1:npartp)
          endif
          read(lin) tmpmpi
          allocate(tmpmpi2(npartp))
          read(lin) tmpmpi2
          pid(npart+1:npart+npartp)=tmpmpi2(1:npartp)
          deallocate(tmpmpi2)
          deallocate(tmpmpi)
          close(lin)
          npart=npart+npartp
       enddo
 
       if (megaverbose) then
          write(*,*) 'x,y,z min=',minval(pos)
          write(*,*) 'x,y,z max=',maxval(pos)
       endif
    else
       call convtoasc(icpu,string)
       filempi=trim(filein)//string(2:6)
 
       open(unit=lin,file=filempi,form='unformatted',status='old')
       read(lin) ncpup
       read(lin) ndimp
       read(lin) npart
       read(lin)
       read(lin) nstar
       read(lin)
       read(lin)
       read(lin)
       if (megaverbose) write(*,*) 'Read file '//trim(filempi)
       
       allocate(tmpmpi(npart))
       allocate(tmpmpi2(npart))
       allocate(pos(3,npart))
       if (velocities) allocate(vel(3,npart))
       allocate(pid(npart))
       read(lin) tmpmpi
       pos(1,1:npart)=tmpmpi(1:npart)*Lbox
       read(lin) tmpmpi
       pos(2,1:npart)=tmpmpi(1:npart)*Lbox
       read(lin) tmpmpi
       pos(3,1:npart)=tmpmpi(1:npart)*Lbox
       if (velocities) then
          read(lin) tmpmpi
          vel(1,1:npart)=tmpmpi(1:npart)
          read(lin) tmpmpi
          vel(2,1:npart)=tmpmpi(1:npart)
          read(lin) tmpmpi
          vel(3,1:npart)=tmpmpi(1:npart)
       endif
       read(lin) tmpmpi
       read(lin) tmpmpi2
       pid(1:npart)=tmpmpi2(1:npart)
       close(lin)
       deallocate(tmpmpi)       
       deallocate(tmpmpi2)
       if (megaverbose) then
          write(*,*) 'x,y,z min=',minval(pos)
          write(*,*) 'x,y,z max=',maxval(pos)
       endif
    endif
  end subroutine read_ramses

  !=======================================================================
  subroutine write_gadget(fileout,npart,nparttot,verbose,megaverbose, &
 &                     nmpi,Lbox,hubble,omega0,omegaL,aexp)
  !=======================================================================
  ! This routine outputs in the GADGET format positions and velocities
  ! of particles in a file.
  !
  ! INPUTS :
  ! --------
  ! fileout (string)      : name of the output file
  ! npart (integer)       : number of particles 
  ! verbose (logical)     : verbose mode (.true. or .false.)
  ! megaverbose (logical) : detailed verbose mode
  ! Lbox (real 4)         : size of the box in Mpc
  ! hubble (real 4)       : H0/100 where H0 is the present time Hubble 
  !                         constant expressed in km/s/Mpc
  ! omega0                : the density parameter
  ! omegaL                : the cosmological constant
  ! aexp                  : the value of the expansion factor normalized
  !                         to unity at present time
  ! pos(3,npart)          : coordinates of the particles in Mpc
  !                         in [0,Lbox]
  ! vel(3,npart)          : velocities of particles in km/s
  !
  ! OUTPUT :
  ! --------
  ! A binary file at the GADGET format with name fileout.
  !
  ! NOTE :
  ! ------
  ! pos and vel are global module variables.
  !=======================================================================
    implicit none
    integer :: npart,nparttot
    integer :: nmpi
    character(len=*) :: fileout
    logical :: verbose,megaverbose
    real(kind=4) :: Lbox,hubble,omega0,omegaL,aexp
  !=======================================================================

    integer :: i,j
    integer :: npart_in(0:5), nall_in(0:5)
    real(kind=8) :: massarr_in(0:5),a_in,redshift_in
    real(kind=8) :: omega0_in,omegaL_in,hubble_in
    integer :: unused_in(64-6-12-2-2-1-1-6-1-1-2-2-2-2)
    integer :: flag_sfr_in,flag_feedback_in,flag_cooling_in,numfiles_in
    real(kind=8) :: xLbox_in
    real(kind=8) :: facco,mass_in_kg,mass_in_sol

    integer, parameter :: lin=10

    ! Physical constants (units : m s kg) ->
    real(kind=8), parameter :: critical_density= 1.8788d-26 ! h^2 kg/m^3
    real(kind=8), parameter :: mega_parsec=3.0857d22
    real(kind=8), parameter :: solar_mass=1.989d30
    ! <-

    if (verbose) write(*,*) 'Output file '//trim(fileout)
    open(unit=lin,file=fileout,form='unformatted',status='unknown',err=1)

    npart_in(0:5)=0
    npart_in(1)=npart
    massarr_in(0:5)=0.0d0
    hubble_in=hubble
    mass_in_kg=(dble(Lbox)**3/dble(nparttot))*mega_parsec**3 &
 &             *omega0*critical_density*hubble_in**2
    mass_in_sol=mass_in_kg/solar_mass
    massarr_in(1)=(mass_in_sol/1.0d10)*hubble_in
    a_in=aexp
    redshift_in=1.0d0/a_in-1.0d0
    flag_sfr_in=0
    flag_feedback_in=0
    nall_in(0:5)=0
    nall_in(1)=nparttot
    flag_cooling_in=0
    numfiles_in=nmpi
    facco=(1000.d0*hubble_in)
    xLbox_in=Lbox*facco
!   xLbox_in=Lbox
    omega0_in=omega0
    omegaL_in=omegaL
    unused_in=0
    if (megaverbose) write(*,*) 'Renormalize positions'
    pos(1:3,1:npart)=pos(1:3,1:npart)*facco
!   pos(1:3,1:npart)=pos(1:3,1:npart)
    if (megaverbose) write(*,*) 'Renormalize velocities'
!   vel(1:3,1:npart)=vel(1:3,1:npart)/sqrt(a_in)
    vel(1:3,1:npart)=vel(1:3,1:npart)/a_in*Lbox*100.0*hubble_in/sqrt(a_in)

    write(lin) (npart_in(i),i=0,5), (massarr_in(i),i=0,5), a_in,  &
 &             redshift_in, flag_sfr_in, flag_feedback_in,  &
 &             (nall_in(i),i=0,5), flag_cooling_in, numfiles_in, &
 &             xLbox_in,omega0_in,omegaL_in,hubble_in, &
 &             unused_in
    if (megaverbose) &
 &  write(*,*) (npart_in(i),i=0,5), (massarr_in(i),i=0,5), a_in,  &
 &             redshift_in, flag_sfr_in, flag_feedback_in,  &
 &             (nall_in(i),i=0,5), flag_cooling_in, numfiles_in, &
 &             xLbox_in,omega0_in,omegaL_in,hubble_in, &
 &             unused_in
    if (megaverbose) write(*,*) 'Output positions'
       if (megaverbose) then
          write(*,*) 'x,y,z min=',minval(pos)
          write(*,*) 'x,y,z max=',maxval(pos)
       endif
    write(lin) ((pos(i,j),i=1,3),j=1,npart)
    if (megaverbose) write(*,*) 'Output velocities'
!      if (megaverbose) then
          write(*,*) 'vx,vy,vz min=',minval(vel)
          write(*,*) 'vx,vy,vz max=',maxval(vel)
!      endif
    write(lin) ((vel(i,j),i=1,3),j=1,npart)
    if (megaverbose) write(*,*) 'Output particle identities'
    write(lin) (pid(j),j=1,npart)
       if (megaverbose) then
          write(*,*) 'pid min=',minval(pid)
          write(*,*) 'pid max=',maxval(pid)
       endif
    close(lin)

    if (verbose) write(*,*) 'The output file has been successfully written.'
    return

1   write(*,*) 'ERROR in write_gadget : I cannot open the output file'
    STOP

  end subroutine write_gadget

  !=======================================================================
  subroutine convtoasc(number,sstring)
  !=======================================================================
  ! To convert an integer smaller than 999999 to a 6 characters string
  !=======================================================================
    implicit none
    integer :: number, istring, num, nums10, i
    character(len=6) :: sstring
    character(len=10), parameter :: nstring='0123456789'
    
    num=1000000
    nums10=num/10
    do i=1,6
       istring=1+mod(number,num)/nums10
       sstring(i:i)=nstring(istring:istring)
       num=num/10
       nums10=nums10/10
    enddo
  end subroutine convtoasc

end module gadget_ramses_tools

