module r2g_common
  use gadget_ramses_tools

  character(len=255) :: filein,fileou,config
  real(kind=4) :: hubble_in,omega0_in,omegal_in,aexp_in,Lbox_in
  logical :: verbose,megaverbose,read_mass

end module r2g_common
