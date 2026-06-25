#!/bin/bash -l

#SBATCH --ntasks 512
#SBATCH -J ecosmog_v
#SBATCH -o ./logs/ecosmog_v.%J.out
#SBATCH -e ./logs/ecosmog_v.%J.err
#SBATCH -p cosma8
#SBATCH -A dp203
#SBATCH --exclusive
#SBATCH -t 72:00:00
#SBATCH --mail-type=END                          # notifications for job done & fail
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=FAIL   
#SBATCH --mail-user=hjkf89@durham.ac.uk


module purge
module load cosma
module load intel_comp/2024.2.0 compiler-rt tbb compiler mpi
#load the modules used to build your program.
#module load intel_comp/c5/2016
#module load intel_comp/c4/2015
#module load platform_mpi/9.1.2sbatch run_cosma7.bash
#module load hdf5/1.8.14

#to run sbatch run_cosma8.bash

# Run the program
#
mpirun -np $SLURM_NTASKS ./bin/ramses3d ./namelist/cosmo.nml
