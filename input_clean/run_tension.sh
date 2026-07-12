#$ -o log.txt

# Parallel Environment request.  Set your number of processors here
#$ -pe mpich 1
# Run job through bash shell
#$ -S /bin/bash

# Indicator of program running
touch temp.txt

# Add the intel Fortran Compiler Module
source /home/dxia/intel/oneapi/setvars.sh intel64

echo Got $NSLOTS processors.
echo Machines:
echo JOBNAME: $JOBNAME
echo JOBN0: $JOBN0
echo JOB_ID: ${JOB_ID}
cat $TMPDIR/machines

cwd=$(pwd)
echo pwd: $cwd

# ===============================================================
#                           Setting Up
# ===============================================================

# Define the Abaqus particulars
JOB_NAME=tension_linear_hybrid
INPUT_FILE=${cwd}/${JOB_NAME}.inp

# ABAQUS_ARGS="user=umat.f -inter"
ABAQUS_ARGS="cpus=1  mp_mode=mpi user=umat.f interactive"
ABAQUS="/cm/shared/apps/SIMULIA/var/Commands/abq2020"

## Run the job
rm ${JOB_NAME}.lck
ulimit -s unlimited
$ABAQUS job=${JOB_NAME} input=${INPUT_FILE} ${ABAQUS_ARGS}

rm temp.txt
