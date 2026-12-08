#!/bin/bash
#SBATCH --job-name=harps
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --ntasks=64
#SBATCH --time=00:10:00

# Load/activate whatever environment you normally use here.
source ~/spack/share/spack/setup-env.sh
spack load petsc
spack load openmpi
export LD_LIBRARY_PATH=$(spack location -i petsc)/lib:$LD_LIBRARY_PATH

# Compile the code
# make

# Run the code
mpirun -np 64 ./harps.exe \
                input/3D_CFD.in

