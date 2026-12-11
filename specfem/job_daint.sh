#!/bin/bash -l
# job_daint.sh - run SPECFEM3D_GLOBE on Daint (Alps, GH200), one GPU per MPI rank.
#
#   sbatch job_daint.sh mesh+solve      forward run (mesher, then solver)
#   sbatch job_daint.sh solve           kernel run (mesh already exists)
#
# Submit from the specfem3d_globe folder, from OUTSIDE a uenv session.
# --ntasks must equal 6 * NPROC_XI * NPROC_ETA of the Par_file (24 for NPROC = 2).
#
#SBATCH --job-name=discFWI
#SBATCH --account=sm115
#SBATCH --time=02:00:00
#SBATCH --ntasks=24
#SBATCH --gpus-per-task=1
#SBATCH --uenv=prgenv-gnu/26.9:v2@daint%gh200
#SBATCH --view=default
#SBATCH --output=discFWI_%j.log

cd $SLURM_SUBMIT_DIR
WHAT=${1:-mesh+solve}

if [ "$WHAT" = "mesh+solve" ]; then
  srun --mpi=cray_shasta ./bin/xmeshfem3D
fi
srun --mpi=cray_shasta ./bin/xspecfem3D
