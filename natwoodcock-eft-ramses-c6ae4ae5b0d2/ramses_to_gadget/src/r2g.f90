!=======================================================================
program r2g
!=======================================================================
  write(*,*) 'Welcome to r2g.'
  call default
  call input_params
  call do_job
  write(*,*) 'END of r2g.'
end program r2g

!=======================================================================
subroutine default
!=======================================================================
  use r2g_common
  implicit none

  verbose=.true.
  megaverbose=.true.
  filein='/gpfs/data/bl267/genpar/runs/dgp/ramses_lin_run/runs/R1/data/output_00011/part_00011.out'
  fileou='/gpfs/data/bl267/genpar/runs/dgp/ramses_lin_run/runs/R1/gadget_data/a1.0/gadget.'
! numfiles_in=240
  hubble_in=0.66 
  omega0_in=0.258
  omegal_in=0.742
  aexp_in=1.0
  Lbox_in=200.0
end subroutine default

!=======================================================================
subroutine input_params
!=======================================================================
  use r2g_common
  implicit none
  integer :: iargc
  character*255 argument
  integer, parameter :: lsin=15

  namelist/input/verbose,megaverbose,filein,fileou,hubble_in,omega0_in,omegal_in,aexp_in,Lbox_in

  if (iargc() == 1) then
     call getarg(1,config)
  elseif (iargc() > 1) then
     write(*,*) 'USAGE : r2g config_file_name'
     STOP
  endif

  open(unit=lsin,file=config,form='formatted',status='old',err=9)

  read(lsin,input,end=1)

1 close(lsin)
  return

9 write(*,*) 'ERROR in input_params :'
  write(*,*) 'Impossible to open the following config file :'
  write(*,*) trim(config)
  STOP

end subroutine input_params

!=======================================================================
subroutine do_job
!=======================================================================
use r2g_common
implicit none
real(kind=4) :: Lbox

Lbox=Lbox_in/hubble_in

call ramses_to_gadget(filein,fileou,verbose,megaverbose,Lbox,hubble_in,omega0_in,omegal_in,aexp_in)

end subroutine do_job
