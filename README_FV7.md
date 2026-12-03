# EFT-RAMSES FV7 (default Vainshtein-FV method from 2026-12-03)

Git worktree of code/EFT-RAMSES_FV, branch `fv7`, created at commit 559c59d (= head of `fv-hybrid`).
bin/ holds the build copied from code/EFT-RAMSES_FV_hybrid/bin; bin/ramses3d is identical
(md5 f0da42963cc8e9381797ca978483e54a) to runs/VainshteinFV/ramses3d_fv-hybrid_559c59d,
the binary used by runs/VainshteinFV/amr_ndgp_fv_w1_lin7conv.

FV7 is selected by namelist switches (all default off), as in that run's cosmo.nml:

    fv_omega=1.0d0
    fv_lin7=.true.
    mg_stop_all_levels=.true.
    (fv_hybrid left .false. -> FV operator on all levels)

Code: poisson/fv_ma_extradof.f90 (FV operator, fv7_target), poisson/multigrid_fine_{fine,coarse}_extradof.f90
(smoother/residual), poisson/multigrid_fine_commons_extradof.f90 (stopping rules), poisson/extradof_parameters.f90
and amr/read_params.f90 (switches).
