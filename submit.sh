#!/usr/bin/env bash
# Created by Alec Glisman (GitHub: @alec-glisman) on May 3rd, 2022
#
# NOTE:
#   - Submit this script with: `sbatch [this_filename]`
#   - ln: login node (zeal)
#   - cn: compute node (node01, node02, etc.)
#   - MINIMUM NTASKS = 2, as slurm will not assign a single task to a compute node
#     due to thread/core distinction.
#
# REVIEW:
#   - Commands: https://slurm.schedmd.com/sbatch.html
#   - Job state codes: https://hpc-docs.uni.lu/jobs/reason-codes/
#   - Preemption: https://slurm.schedmd.com/preempt.html#:~:text=Slurm%20offers%20the%20ability%20to,priority%20queue%20may%20get%20suspended.
#

# SECTION: Slurm configuration
# Node configuration
#SBATCH --account=zgw            # OPTIONS: [burst, zgw, dow]
#SBATCH --qos=zgw             # OPTIONS: [normal, burst, dow-lowp, dow, zgw, debug, admin]
#SBATCH --partition=subset       # OPTIONS: [subset, all]
#SBATCH --nodes=1                # number of nodes to run tasks on
##SBATCH --exclude=node[13,14]
#SBATCH --ntasks=2               # number of processor threads (i.e. tasks) across all nodes (min: 2, max: ln 16, cn 32)
##SBATCH --ntasks-per-node=10
#SBATCH --gres=gpu:0             # number of GPUs (ln 1 3070Ti, cn 2 3080Ti)
#SBATCH --gpu-bind=closest       # bind each task to the GPU(s) which are closest
#SBATCH --mem=4G                 # amount of RAM (64 Gb total on each node)

# Job information
#SBATCH --job-name=BCP_fftw       # job name
#SBATCH --time=48:00:00           # walltime (max: burst/dow, 7 days; zgw: 2 days)


# Email notification
#SBATCH --mail-user=cduan24@caltech.edu  # Replace with your email address
#SBATCH --mail-type=BEGIN,END,FAIL         # Notify when the job begins, ends, or fails


# Runtime I/O
##SBATCH -o slurm-%x-node_%N-jobid_%j.out # STDOUT
#SBATCH -o /dev/null   # discard STDOUT
#SBATCH -e slurm-%x-node_%N-jobid_%j.err # STDERR
# !SECTION




# Execute the compiled program
./PB


