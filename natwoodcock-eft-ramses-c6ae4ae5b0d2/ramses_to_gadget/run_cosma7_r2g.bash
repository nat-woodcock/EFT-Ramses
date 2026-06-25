#!/bin/bash -l

#SBATCH --ntasks 1
#SBATCH -J r2g_001 
#SBATCH -o r2g_001.%J.out
#SBATCH -e r2g_001.%J.err
#SBATCH -p cosma7
#SBATCH -A dp203  
#SBATCH --exclusive
#SBATCH -t 12:00:00
#SBATCH --mail-type=END                          # notifications for job done & fail
#SBATCH --mail-user=baojiu.li@durham.ac.uk

#module purge
#load the modules used to build your program.
module purge
module load gnu_comp/11.1.0
module load openmpi/4.1.4
module load hdf5/1.10.3

# Run the program
#
export LD_LIBRARY_PATH=/cosma/local/fftw/intel_2018_intel_mpi_2018/2.1.5/lib/
export LDFLAGS=-L/cosma/local/fftw/intel_2018_intel_mpi_2018/2.1.5/lib/

